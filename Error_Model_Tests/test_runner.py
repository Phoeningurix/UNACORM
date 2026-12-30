"""
Checks for run_overnight.py. Runs inside the container:
    start.ps1 -Check
"""

import os
import random
import sys
import time

import run_overnight as ow  # restarts Python once with a fixed hash seed

import numpy as np

failed = False


def check(name, ok, info=""):
    global failed
    failed |= not ok
    print(("ok      " if ok else "FAILED  ") + name + (f"  ({info})" if info else ""), flush=True)


# The fast lookup has to give exactly the sequences of the original code
random.seed(7)
seqs = ["".join(random.choices("ACGT", k=random.randint(60, 200))) for _ in range(400)]
for filename in ("simulate_errors.py", "simulate_errors_ts_tv.py"):
    slow, fast = ow.load_module(filename, "slow"), ow.load_module(filename, "fast")
    fast.list_modify_sequences = ow.fast_list_modify_sequences(fast)
    same = True
    for seed in range(5):
        for multiplier in (0.01, 0.5, 2.5):
            results = []
            for module in (slow, fast):
                random.seed(seed)
                np.random.seed(seed)
                results.append(module.tuple_simulate_errors(list(seqs), multiplier))
            same &= results[0] == results[1]
    check(f"fast lookup = {filename}", same)

# uniform: all three substitutes equally likely
models = ow.load_error_models()
long = ["A" * 200000]
for name, expected in (("ts_tv", 0.5), ("uniform", 1 / 3)):
    module_result, _ = models[name](long, 2.5)
    # insertions are uniform too, so remove their small share by tolerance
    g, c, t = (module_result[0].count(x) for x in "GCT")
    check(f"{name}: share of transitions", abs(g / (g + c + t) - expected) < 0.04, f"{g / (g + c + t):.3f}")


# Processes that hang, crash, or fail
def worker_hangs(args, path_result, path_output, seed):
    os.setsid()
    if os.fork() == 0:  # a second process, like DNA_Aeon's decoder
        time.sleep(98765)
    while True:
        pass


def worker_crashes(args, path_result, path_output, seed):
    os.setsid()
    os.abort()


def worker_eats_memory(args, path_result, path_output, seed):
    os.setsid()
    blocks = []
    while True:
        blocks.append(np.ones(10**7))  # 80 MB each


os.makedirs(ow.PATH_WORK, exist_ok=True)
start = time.time()
kind, message, *_ = ow.run_limited(worker_hangs, (), 3, 0, 2)
check("endless decoder is stopped", kind == "timeout" and time.time() - start < 6, message)
kind, message, seconds, _ = ow.run_limited(worker_crashes, (), 60, 0, 2)
check("crash is noticed at once", kind == "crash" and seconds < 5, f"{message}, {seconds:.1f} s")
kind, message, seconds, peak = ow.run_limited(worker_eats_memory, (), 120, 0, 2)
check("too much memory is noticed", kind == "memory" and peak > 2, f"{message}, {seconds:.1f} s")


def worker_memory_error(args, path_result, path_output, seed):
    os.setsid()
    with open(path_result, "wb") as file:
        ow.pickle.dump(("error", "MemoryError: Unable to allocate 900 TiB"), file)


def worker_plain_error(args, path_result, path_output, seed):
    os.setsid()
    block = np.ones(4 * 10**7)  # 0.3 GB
    time.sleep(1.5)
    with open(path_result, "wb") as file:
        ow.pickle.dump(("error", "KeyError: 'AA'"), file)


open(os.path.join(ow.PATH_WORK, "output.txt"), "w").close()
kind, message, *_ = ow.run_limited(worker_memory_error, (), 60, 0, 2)
check("memory error is recognized", kind == "memory", message)
kind, message, _, peak = ow.run_limited(worker_plain_error, (), 60, 0, 2)
check("other errors stay errors, memory is measured", kind == "error" and 0.25 < (peak or 0) < 1, f"{message}, {peak} GB")

with open(os.path.join(ow.PATH_WORK, "output.txt"), "w") as file:
    file.write("ValueError: first cause\nRuntimeError: decoder failed with exit code 1\n"
               "subprocess.CalledProcessError: Command returned non-zero exit status 1.\n")  # fmt: skip
check("the original cause is reported", ow.last_output_line().startswith("ValueError: first cause -> RuntimeError"))

# Rounds: every codec gets the same runs, and incomplete rounds are left out
test = ow.Test.__new__(ow.Test)
test.settings = {"rounds": True, "codecs": ["A", "B"], "models": ["original", "markov"],
                 "multipliers": [1, 2], "years": [5], "runs": 3}  # fmt: skip
jobs = [job for run in (1, 2) for codec in "AB" for job in test.round_jobs(codec, run, test.settings["models"])]
check("a round has every level once", len(jobs) == len(set(jobs)) == 2 * 2 * 4)
for number, expected in ((16, 2), (15, 1), (8, 1), (7, 0)):
    test.rows = [dict(Codec=c, Model=m, Level=l, Run=r) for c, m, l, r in jobs[:number]]
    test.use_complete_rounds()
    kept = number if expected == 0 else 8 * expected
    check(f"{number} of 16 runs: {expected} complete rounds", test.rounds_shown == expected and len(test.rows) == kept)
# Search for the drop of the success rate: 3 extra levels around it
test.settings = {"rounds": True, "show_all_runs": True, "codecs": ["A"], "models": ["original", "markov"],
                 "multipliers": [0.05, 0.1, 0.2, 0.3], "years": [1000, 2000], "runs": 3, "search": ["A"],
                 "search_steps": 3}  # fmt: skip
test.log, test.draw_in_between, tried = lambda text: None, lambda: None, []
works = {"none": lambda x: True, "original": lambda x: x < 0.16, "markov": lambda x: True}


def fake_jobs(title, jobs):
    for c, m, l, r in jobs:
        if not any(x["Run"] == r for x in test.rows_of(c, m, l)):
            tried.append((m, l, r))
            test.rows.append(dict(Codec=c, Model=m, Level=l, Run=r, Success=works[m](l)))
    return True


test.do_jobs, test.rows = fake_jobs, []
for run in (1, 2, 3):
    fake_jobs("", test.round_jobs("A", run, test.settings["models"]))
tried.clear()
test.search_drop()
extra = [0.15, 0.175, 0.1625]
check("the search halves the range, 3 runs each", tried == [("original", x, r) for x in extra for r in (1, 2, 3)], tried)
tried.clear()
test.search_drop()
check("a finished search is not repeated", not tried)
test.rows = [r for r in test.rows if not (r["Level"] == 0.1625 and r["Run"] > 1)]
test.search_drop()
check("an interrupted search continues", tried == [("original", 0.1625, 2), ("original", 0.1625, 3)], tried)
check("extra levels are in the graphs, not in the rounds",
      test.levels("original") == [0.05, 0.1, 0.15, 0.1625, 0.175, 0.2, 0.3] and len(test.round_jobs("A", 1, ["original"])) == 5)
number = len(test.rows)
test.use_complete_rounds()
check("show_all_runs keeps every run", len(test.rows) == number and test.rounds_shown == 3)

# Too much memory with many sequences at the same time: repeat with fewer
import tempfile

with tempfile.TemporaryDirectory() as folder:
    test.path, test.settings["aeon_threads"], threads = folder, 6, []
    original, ow.set_aeon_threads = ow.set_aeon_threads, threads.append
    test.rows = []
    test.add_row(Codec="DNA_Aeon", Model="original", Level=0.1, Run=1, Status="OK", Message="one\ntwo")
    bad = test.add_row(Codec="DNA_Aeon", Model="original", Level=0.2, Run=1, Status="OUT_OF_MEMORY")
    first, again = test.needs_fewer_threads(bad), test.needs_fewer_threads(bad)
    ow.set_aeon_threads = original
    with open(os.path.join(folder, "results.csv"), encoding="utf-8") as file:
        lines = file.read().splitlines()
    check("too much memory: run taken back, then 4 at the same time",
          first and not again and threads == [4] and len(test.rows) == 1 and len(lines) == 2 and "0.1" in lines[1])

time.sleep(0.5)
left = 0
for pid in filter(str.isdigit, os.listdir("/proc")):
    try:
        stat = open(f"/proc/{pid}/stat").read().rsplit(")", 1)[1].split()
        left += b"test_runner" in open(f"/proc/{pid}/cmdline", "rb").read() and int(pid) != os.getpid() and stat[0] != "Z"
    except OSError:
        pass
check("nothing keeps running", left == 0, f"{left} left")

print("\nSome checks FAILED" if failed else "\nAll checks passed")
sys.exit(failed)
