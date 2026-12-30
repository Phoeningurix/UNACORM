"""
Compares how often DNA codecs recover a file under different error models.

Start it with start.ps1 (see there). This script runs inside the UNACORM
container. It does not change any project file.

What happens:
    The test runs in rounds. In every round, each codec runs once without errors
    and once at every error level of every error model. So after each complete
    round, all codecs have the same number of runs at every level. The next round
    then repeats everything with other random errors, up to --runs rounds.
    All codecs have the same time limit and the same memory limit, and no level
    is left out because of earlier failures.
    Tables and graphs are written after every round, and after a stop. They use
    complete rounds only (if even the first one is incomplete: all runs).

Error models:
    original  simulate_errors.py              level = error multiplier
    ts_tv     simulate_errors_ts_tv.py        level = error multiplier
    uniform   simulate_errors_ts_tv.py with equal weights for all bases
              (off by default)                level = error multiplier
    markov    simulate_errors_markov.py       level = years
    mesa      MESA, storage step only (off by default)   level = years

Status of a run:
    OK              the whole file was recovered
    WRONG_OUTPUT    the codec returned a file, but it differs
    NO_OUTPUT       the decoder ended without returning anything
    DECODE_CRASHED  the decoder stopped with an error
    ENCODE_FAILED   the codec couldn't encode the file
    TIMEOUT         the codec was stopped because it took too long
    OUT_OF_MEMORY   the codec was stopped because it needed too much memory
                    (errors can turn a stored length into a huge number)
    TEST_ERROR      this script had a problem, the codec is not to blame
    SKIPPED         not run (only in tests from before 27 December 2026)

TIMEOUT and OUT_OF_MEMORY say that the codec did not finish within the limits of
this test. They do not show that it can't correct the errors.
"""

import os
import sys

# Makes results repeatable: Python otherwise shuffles the order of sets, which
# simulate_errors.py uses to draw bases.
if os.environ.get("PYTHONHASHSEED") != "0":
    os.environ["PYTHONHASHSEED"] = "0"
    os.execv(sys.executable, [sys.executable] + sys.argv)

import argparse
import bisect
import concurrent.futures
import copy
import csv
import difflib
import importlib.util
import json
import math
import multiprocessing
import pickle
import random
import re
import resource
import shutil
import signal
import subprocess
import threading
import time
import traceback
import zlib

import numpy as np

# ---------------------------------------------------------------- settings --
PATH_HERE = os.path.dirname(os.path.abspath(__file__))
PATH_TEST_DATA = os.path.join(os.path.dirname(PATH_HERE), "Custom_Data")
PATH_RESULTS = os.path.join(PATH_HERE, "results")
PATH_SOURCE = os.environ.get("UNACORM_SOURCE", "/app/Source")
# Working files of the codecs. The path is short, because some codecs store it
# in a header of limited size.
PATH_WORK = os.path.join(os.path.dirname(PATH_SOURCE), "_ow")

CODECS = ["SimpleCode", "RepetitionCode", "XORBasedCode", "RaptorCode", "DNA_Aeon"]
MODELS = ["original", "ts_tv", "markov"]
MULTIPLIERS = [0.01, 0.025, 0.05, 0.1, 0.2, 0.3, 0.5, 1, 1.5, 2, 2.5]
YEARS = [1, 10, 50, 100, 250, 500, 1000, 2000, 3000, 5000, 10000, 15000, 20000, 25000]
TIME_MODELS = ("markov", "mesa")  # these have years as levels

# DNA_Aeon's decoder deletes a file that its encoder made, so it has to encode
# again before every decoding.
ENCODE_EVERY_TIME = ("DNA_Aeon",)
STOPPED = ("TIMEOUT", "OUT_OF_MEMORY")  # stopped by a limit of this test
AEON_SAFE_THREADS = 4  # needs about 7.5 GB; used if a higher number needs too much

COLUMNS = [
    "Codec", "Model", "Level", "Run", "Status", "Success", "Exact_match",
    "Correct_bits_percent", "Decoded_bits", "Original_bits", "Encoded_nt",
    "Sequences", "Substitutions", "Deletions", "Insertions",
    "Base_error_ratio", "Encode_s", "Simulate_s", "Decode_s", "Peak_memory_GB", "Seed",
    "Message", "Note",
]  # fmt: skip
NO_ERRORS = "none"  # value of "Model" for the runs without errors


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    numbers = lambda text: [float(x) for x in text.split(",") if x.strip()]
    names = lambda text: [x.strip() for x in text.split(",") if x.strip()]
    parser.add_argument("--file", help="input file, relative to Custom_Data/")
    parser.add_argument("--codecs", type=names, default=CODECS)
    parser.add_argument("--models", type=names, default=MODELS)
    parser.add_argument("--multipliers", type=numbers, default=MULTIPLIERS)
    parser.add_argument("--years", type=numbers, default=YEARS)
    parser.add_argument("--runs", type=int, default=3)
    parser.add_argument("--max-hours", type=float, default=8)
    parser.add_argument("--timeout", type=float, default=10,
                        help="minutes for encoding and for decoding, all codecs")  # fmt: skip
    parser.add_argument("--max-memory-gb", type=float, default=12,
                        help="a codec that uses more memory is stopped")  # fmt: skip
    parser.add_argument("--aeon-threads", type=int, default=0,
                        help="sequences that DNA_Aeon decodes at the same time"
                        " (0: as in its config.json). Fewer need less memory")  # fmt: skip
    parser.add_argument("--mesa-max-minutes", type=float, default=3,
                        help="skip MESA for a codec if one run takes longer")  # fmt: skip
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--no-mesa", action="store_true",
                        help="start no (more) MESA runs; existing ones are kept")  # fmt: skip
    parser.add_argument("--strict", action="store_true",
                        help="graphs count only bit-for-bit identical files")  # fmt: skip
    parser.add_argument("--resume", help="name of a folder in results/")
    parser.add_argument("--plot-only", action="store_true",
                        help="only redraw tables and graphs of --resume")  # fmt: skip
    return parser.parse_args()


# ----------------------------------------------------------- error models --
def fast_list_modify_sequences(module):
    """
    Replacement for list_modify_sequences() of simulate_errors.py and
    simulate_errors_ts_tv.py. It gives exactly the same sequences for the same
    seed (see test_runner.py), but finds the sequence of each position with a
    sorted search. The original compares every position with every sequence,
    which takes up to an hour per run for large files.
    """

    def list_modify_sequences(seqs, number_subs, number_dels, number_ins):
        ends = np.cumsum([len(seq) for seq in seqs])
        total = int(ends[-1])

        def choose(number):
            positions = np.random.choice(total, number, replace=False)
            positions = positions[positions > 0]  # as in the original
            by_sequence = {}
            index = np.searchsorted(ends, positions, side="left")
            for position, i in zip(positions.tolist(), index.tolist()):
                start = int(ends[i - 1]) if i else 0
                by_sequence.setdefault(i, []).append(position - start - 1)
            return by_sequence

        subs, ins, dels = choose(number_subs), choose(number_ins), choose(number_dels)
        return [
            module.string_modify_sequence(
                seq, subs.get(i, []), ins.get(i, []), dels.get(i, [])
            )
            for i, seq in enumerate(seqs)
        ]

    return list_modify_sequences


def load_module(filename, name):
    spec = importlib.util.spec_from_file_location(
        name, os.path.join(PATH_SOURCE, filename)
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def load_error_models():
    """Return {model name: function(sequences, level) -> (sequences, counts)}"""
    original = load_module("simulate_errors.py", "ow_original")
    ts_tv = load_module("simulate_errors_ts_tv.py", "ow_ts_tv")
    uniform = load_module("simulate_errors_ts_tv.py", "ow_uniform")
    uniform._FLOAT_TRANSITION_WEIGHT = 1.0
    uniform._DICT_SUBSTITUTION_TABLE = uniform._dict_build_substitution_table()
    for module in (original, ts_tv, uniform):
        module.list_modify_sequences = fast_list_modify_sequences(module)
    markov = load_module("simulate_errors_markov.py", "ow_markov")
    return {
        "original": original.tuple_simulate_errors,
        "ts_tv": ts_tv.tuple_simulate_errors,
        "uniform": uniform.tuple_simulate_errors,
        "markov": lambda seqs, years: markov.tuple_simulate_errors(seqs, round(years * 12)),
        "mesa": mesa_simulate,
    }


MESA_HOST = os.environ.get("MESA_HOST", "host.docker.internal")
MESA_THREADS = 20
# Every sequence needs its own connection to MESA. After about 15,000 of them,
# no new ones are possible until the old ones are released, which takes a minute
# or two. So wait for up to this many seconds before giving up.
MESA_WAIT = 300


def mesa_simulate(seqs, years):
    """
    Let MESA simulate storage only. Synthesis, PCR, and sequencing are left out,
    because their errors don't depend on the storage time. The rates come from
    mesa.json. One "cycle" of the storage step is one month.
    """
    import requests

    with open(os.path.join(PATH_SOURCE, "mesa.json"), encoding="utf-8") as file:
        config = json.load(file)
    storage = config["err_simulation_order"]["Storage/PCR"][0]
    storage["cycles"] = round(years * 12)
    config["err_simulation_order"] = {
        "Synthesis": [], "Storage/PCR": [storage], "Sequencing": [],
    }  # fmt: skip
    config["asHTML"] = False
    config["retention_time"] = 1  # otherwise MESA stores every result for a year
    # Without a seed per sequence, sequences could get identical errors
    seeds = np.random.randint(1, 2**32 - 1, size=len(seqs), dtype=np.int64).tolist()

    gave_up = threading.Event()

    def one(job):
        # One sequence per request: with several, MESA multiplies the error
        # rate by the number of cycles again for each further sequence
        seq, seed = job
        payload = dict(config, sequence=[seq], random_seed=str(seed))
        attempt = 0
        waiting_since = None
        while True:
            if gave_up.is_set():  # another sequence failed, so the run is lost
                raise RuntimeError("MESA run was given up")
            try:
                response = requests.post(
                    f"http://{MESA_HOST}:5000/api/all", json=payload, timeout=240
                )
                response.raise_for_status()
                result = response.json()[seq]
                break
            except requests.ConnectionError:
                waiting_since = waiting_since or time.time()
                if time.time() - waiting_since > MESA_WAIT:
                    gave_up.set()
                    raise
                time.sleep(5)
            except (requests.RequestException, ValueError, KeyError):
                attempt += 1
                if attempt == 4:
                    gave_up.set()
                    raise
                time.sleep(2 * attempt)
        marked = result["modified_sequence"]
        mismatches = sum(
            entry["errors"].count("Error Type: mismatch")
            for entry in result["res"]["modify"]
        )
        # MESA writes a space for a deleted base
        modified = marked.replace(" ", "")
        deletions = len(marked) - len(modified)
        insertions = len(marked) - len(seq)
        return modified, mismatches, deletions, insertions

    with concurrent.futures.ThreadPoolExecutor(MESA_THREADS) as pool:
        results = list(pool.map(one, zip(seqs, seeds)))
    subs, dels, ins = (sum(r[i] for r in results) for i in (1, 2, 3))
    total = sum(len(seq) for seq in seqs)
    return [r[0] for r in results], {
        "Number_of_substitutions": subs,
        "Number_of_deletions": dels,
        "Number_of_insertions": ins,
        "Base_error_ratio": (subs + dels + ins) / total,
    }


# --------------------------------------------- running a codec with a limit --
def seed_everything(seed):
    """
    Fixed random numbers for a codec, only in its own process. RaptorCode also
    uses two sources that ignore the normal seeds, for choosing its packets and
    for filling up its last block: RandomState() without a seed and os.urandom.
    Not covered: XORBasedCode's C++ decoder fills lost blocks with random data,
    and DNA_Aeon starts other programs. XORBasedCode's wrong files can therefore
    differ between two tests.
    """
    random.seed(seed)
    np.random.seed(seed)
    source = random.Random(seed)

    class SeededRandomState(np.random.RandomState):
        def __init__(self, seed=None):
            super().__init__(source.getrandbits(32) if seed is None else seed)

    np.random.RandomState = SeededRandomState
    os.urandom = source.randbytes


def codec_worker(args, path_result, path_output, seed):
    """Runs in its own process, so that it can be stopped if it hangs."""
    os.setsid()  # own process group: killing it also kills what it started
    # Everything that the codec prints goes into a file, also from C++ code
    output = os.open(path_output, os.O_WRONLY | os.O_CREAT | os.O_TRUNC)
    os.dup2(output, 1)
    os.dup2(output, 2)
    seed_everything(seed)
    try:
        import utilities as uti

        result = ("result", uti.np_list_encode_decode(*args))
    except BaseException as error:  # also exit(), which RepetitionCode calls
        traceback.print_exc()
        result = ("error", f"{type(error).__name__}: {error}")
    sys.stdout.flush()
    with open(path_result + ".tmp", "wb") as file:
        pickle.dump(result, file)
    os.replace(path_result + ".tmp", path_result)


def group_memory_gb(group):
    """Memory (including swap) of all processes in a process group."""
    total = 0
    for pid in filter(str.isdigit, os.listdir("/proc")):
        try:
            if os.getpgid(int(pid)) != group:
                continue
            with open(f"/proc/{pid}/smaps_rollup") as file:
                for line in file:
                    # Pss: memory shared by several processes is split up
                    if line.startswith(("Pss:", "SwapPss:")):
                        total += int(line.split()[1])
        except OSError:  # the process has just ended
            pass
    return total / 1024**2


PATH_AEON_CONFIG = os.path.join(PATH_SOURCE, "Encodings", "DNA_Aeon", "config.json")


def set_aeon_threads(number, path=PATH_AEON_CONFIG):
    """
    Set how many sequences DNA_Aeon decodes at the same time, only in the
    container. 0 restores the original value, which is kept in a second file.
    """
    path_original = path + ".original_threads"
    if not number and not os.path.exists(path_original):
        return
    with open(path) as file:
        config = json.load(file)
    if number and not os.path.exists(path_original):
        with open(path_original, "w") as file:
            file.write(str(config["general"]["threads"]))
    if not number:
        with open(path_original) as file:
            number = int(file.read())
        os.remove(path_original)
    config["general"]["threads"] = number
    with open(path, "w") as file:
        json.dump(config, file, indent=4)


def oom_kills():
    """How many programs Linux has stopped so far because memory ran out."""
    with open("/proc/vmstat") as file:
        for line in file:
            if line.startswith("oom_kill "):
                return int(line.split()[1])
    return 0


def run_limited(target, args, limit, seed, max_memory_gb):
    """
    Run target in a new process for at most limit seconds and max_memory_gb.

    Returns: (kind, value, seconds, peak memory in GB). kind is "result",
    "error", "crash" (the process died without a Python error, e.g. in C++ code),
    "timeout", or "memory". The peak is None if the process was too short to
    measure it.
    """
    # No memory dumps of crashed codecs: Docker Desktop needs 40 s for each. The
    # value 1 (not 0) is what turns them off there.
    resource.setrlimit(resource.RLIMIT_CORE, (1, 1))
    path_result = os.path.join(PATH_WORK, "result.pkl")
    path_output = os.path.join(PATH_WORK, "output.txt")
    if os.path.exists(path_result):
        os.remove(path_result)
    process = multiprocessing.Process(
        target=target, args=(args, path_result, path_output, seed)
    )
    kills = oom_kills()
    start = time.time()
    process.start()
    peak = 0
    try:
        too_much = False
        while process.is_alive() and time.time() - start < limit:
            # Returns at once when the process ends. Short steps at first, so
            # that the memory of fast codecs is measured too.
            process.join(0.02 if time.time() - start < 1 else 0.2)
            memory = group_memory_gb(process.pid)
            peak = max(peak, memory)
            if memory > max_memory_gb:
                too_much = True
                break
        finished = not process.is_alive()
    finally:  # also when this script is stopped
        try:
            os.killpg(process.pid, signal.SIGKILL)
        except ProcessLookupError:
            process.kill()
        process.join()
    seconds = time.time() - start
    peak = round(peak, 3) or None

    if too_much:
        return "memory", f"stopped at {peak:.1f} GB of memory", seconds, peak
    if not finished:
        return "timeout", f"stopped after {seconds / 60:.1f} minutes", seconds, peak
    if os.path.exists(path_result):
        with open(path_result, "rb") as file:
            kind, value = pickle.load(file)
    else:
        kind, value = "crash", f"process died (exit code {process.exitcode})"
    if kind != "result":
        # Failed because of memory, although it stayed below the limit?
        if oom_kills() > kills:
            return "memory", f"Linux stopped a program because memory ran out | {value}", seconds, peak
        text = f"{value} {last_output_line()}"
        if any(x in " ".join([text] + output_lines()) for x in ("MemoryError", "bad_alloc", "Cannot allocate memory")):
            return "memory", f"asked for more memory than there is | {text}", seconds, peak
    return kind, value, seconds, peak


def output_lines():
    """The last lines that the codec printed."""
    try:
        with open(os.path.join(PATH_WORK, "output.txt"), errors="replace") as file:
            return [line.strip() for line in file if line.strip()][-200:]
    except OSError:
        return []


def last_output_line():
    """
    Hint to why the codec failed: the last line that it printed. DNA_Aeon starts
    other programs, and then the last line only says that one of them failed. So
    the errors of those programs are preferred, first the original cause.
    """
    lines = output_lines()
    errors = [
        line for line in lines
        if re.match(r"[\w.]*(Error|Exception)\b", line) and "CalledProcessError" not in line
    ]  # fmt: skip
    if any("CalledProcessError" in line for line in lines) and errors:
        return " -> ".join(dict.fromkeys(errors))[:300]
    return lines[-1][:200] if lines else ""


# --------------------------------------------------------------- the test --
class Test:
    def __init__(self, args):
        self.args = args
        self.rows = []
        if args.resume:
            self.path = os.path.join(PATH_RESULTS, args.resume)
            with open(os.path.join(self.path, "settings.json"), encoding="utf-8") as file:
                self.settings = json.load(file)
            path_rows = os.path.join(self.path, "results.csv")
            if os.path.exists(path_rows):
                with open(path_rows, encoding="utf-8", newline="") as file:
                    self.rows = [self.parse_row(row) for row in csv.DictReader(file)]
        else:
            stem = os.path.splitext(os.path.basename(args.file))[0]
            self.path = os.path.join(
                PATH_RESULTS, stem + "_" + time.strftime("%Y-%m-%d_%H-%M-%S")
            )
            os.makedirs(self.path)
            self.settings = {
                key: getattr(args, key)
                for key in (
                    "file", "codecs", "models", "multipliers", "years", "runs",
                    "seed", "timeout", "max_memory_gb", "aeon_threads", "mesa_max_minutes",
                )  # fmt: skip
            }
            self.settings["rounds"] = True  # older tests had another order
            self.save_settings()
        self.path_file = os.path.join(PATH_TEST_DATA, self.settings["file"])
        self.extension = os.path.splitext(self.settings["file"])[1]
        self.encoded = {}

    @staticmethod
    def parse_row(row):
        for key in COLUMNS:
            value = row.get(key, "")
            if key in ("Codec", "Model", "Status", "Message", "Note"):
                continue
            if value in ("True", "False"):
                row[key] = value == "True"
            else:
                row[key] = None if value == "" else float(value)
        row["Run"] = int(row["Run"])
        return row

    def save_settings(self):
        with open(os.path.join(self.path, "settings.json"), "w", encoding="utf-8") as file:
            json.dump(self.settings, file, indent=2)

    def log(self, text):
        line = time.strftime("%H:%M:%S  ") + text
        print(line, flush=True)
        with open(os.path.join(self.path, "log.txt"), "a", encoding="utf-8") as file:
            file.write(line + "\n")

    def add_row(self, **values):
        row = {key: values.get(key) for key in COLUMNS}
        row["Message"] = (row["Message"] or "").replace("\n", " ")
        row["Note"] = row["Note"] or ""
        self.rows.append(row)
        path = os.path.join(self.path, "results.csv")
        is_new = not os.path.exists(path)
        with open(path, "a", encoding="utf-8", newline="") as file:
            writer = csv.DictWriter(file, COLUMNS)
            if is_new:
                writer.writeheader()
            writer.writerow(row)
        return row

    def rows_of(self, codec, model, level=None):
        return [
            row for row in self.rows
            if row["Codec"] == codec and row["Model"] == model
            and (level is None or row["Level"] == level)
        ]  # fmt: skip

    def planned_levels(self, model):
        return self.settings["years" if model in TIME_MODELS else "multipliers"]

    def levels(self, model, codec=None):
        """The planned levels and those that search_drop() added"""
        return sorted(set(self.planned_levels(model)) | {
            row["Level"] for row in self.rows
            if row["Model"] == model and codec in (None, row["Codec"])
        })  # fmt: skip

    # ---- one run -------------------------------------------------------
    def work_file(self):
        """
        A fresh copy of the input under a name that was never used before. The
        website does the same. Otherwise DNA_Aeon could return the decoded file
        of an earlier run. Codecs need the path relative to Source/.
        """
        self.counter = getattr(self, "counter", 0) + 1
        name = f"{time.time_ns() // 10**6}_{self.counter}{self.extension}"
        path = os.path.join(PATH_WORK, name)
        shutil.copyfile(self.path_file, path)
        return os.path.relpath(path, PATH_SOURCE)

    def encode(self, codec, path_file, limit, seed):
        """Returns (sequences or None, status, message, seconds)"""
        kind, value, seconds, self.encode_peak = run_limited(
            self.worker, (codec, self.bits, path_file, True), limit, seed,
            self.settings["max_memory_gb"],
        )
        if kind == "timeout":
            return None, "TIMEOUT", "encoding " + value, seconds
        if kind == "memory":
            return None, "OUT_OF_MEMORY", "encoding " + value, seconds
        if kind != "result" or not value:
            message = value if kind != "result" else "no sequences returned"
            return None, "ENCODE_FAILED", f"{message} | {last_output_line()}", seconds
        return [str(seq).upper() for seq in value], "OK", "", seconds

    def get_sequences(self, codec, limit, seed):
        """Returns the same as encode() plus the path that decoding needs"""
        if codec not in ENCODE_EVERY_TIME and codec in self.encoded:
            return self.encoded[codec], "OK", "", 0.0, self.shared_file
        path_fasta = os.path.join(self.path, "encoded", codec + ".fasta")
        if codec not in ENCODE_EVERY_TIME and os.path.exists(path_fasta):
            with open(path_fasta, encoding="utf-8") as file:
                seqs = [line.strip() for line in file if not line.startswith(">")]
            self.encoded[codec] = seqs
            return seqs, "OK", "", 0.0, self.shared_file
        path_file = (
            self.work_file() if codec in ENCODE_EVERY_TIME else self.shared_file
        )
        seqs, status, message, seconds = self.encode(codec, path_file, limit, seed)
        if seqs is not None:
            if codec not in ENCODE_EVERY_TIME:
                self.encoded[codec] = seqs
            if not os.path.exists(path_fasta):
                os.makedirs(os.path.dirname(path_fasta), exist_ok=True)
                self.uti._save_fasta(path_fasta, seqs, "encoded")
        return seqs, status, message, seconds, path_file

    def run_once(self, codec, model, level, run, limit):
        key = f"{self.settings['seed']}|{codec}|{model}|{level}|{run}"
        seed = zlib.crc32(key.encode())
        row = dict(Codec=codec, Model=model, Level=level, Run=run, Seed=seed,
                   Success=False, Exact_match=False, Original_bits=len(self.bits))  # fmt: skip

        self.encode_peak = None
        # The DNA is the same for all error models, so its seed doesn't
        # depend on them
        encode_seed = zlib.crc32(f"{self.settings['seed']}|{codec}".encode())
        seqs, status, message, row["Encode_s"], path_file = self.get_sequences(
            codec, limit, encode_seed
        )
        row["Peak_memory_GB"] = self.encode_peak
        if seqs is None:
            self.clean_work()
            return self.add_row(Status=status, Message=message, **row)
        row["Encoded_nt"] = sum(map(len, seqs))
        row["Sequences"] = len(seqs)
        density = len(self.bits) / row["Encoded_nt"]
        if density > 2:
            row["Note"] = (
                f"impossible density of {density:.1f} bits per base (maximum is"
                " 2): this DNA does not contain the file"
            )

        counts = {}
        start = time.time()
        if model != NO_ERRORS:
            random.seed(seed)
            np.random.seed(seed)
            seqs, counts = self.error_models[model](list(seqs), level)
        row["Simulate_s"] = time.time() - start
        row["Substitutions"] = counts.get("Number_of_substitutions", 0)
        row["Deletions"] = counts.get("Number_of_deletions", 0)
        row["Insertions"] = counts.get("Number_of_insertions", 0)
        row["Base_error_ratio"] = counts.get("Base_error_ratio", 0.0)

        kind, value, row["Decode_s"], peak = run_limited(
            self.worker, (codec, seqs, path_file, False), limit, seed,
            self.settings["max_memory_gb"],
        )
        row["Peak_memory_GB"] = max(peak or 0, self.encode_peak or 0) or None
        if kind == "timeout":
            row.update(Status="TIMEOUT", Message="decoding " + value)
        elif kind == "memory":
            row.update(Status="OUT_OF_MEMORY", Message="decoding " + value)
        elif kind != "result":
            row.update(Status="DECODE_CRASHED", Message=f"{value} | {last_output_line()}")
        elif len(value) == 0:
            row.update(Status="NO_OUTPUT", Message=last_output_line())
        else:
            self.judge(row, np.asarray(value).astype(bool))
        self.clean_work()
        return self.add_row(**row)

    def judge(self, row, decoded):
        """Compare the decoded bits with the original and save the file."""
        original = self.bits
        common = min(len(original), len(decoded))
        correct = int((original[:common] == decoded[:common]).sum())
        row["Decoded_bits"] = len(decoded)
        row["Correct_bits_percent"] = 100 * correct / len(original)
        row["Exact_match"] = len(original) == len(decoded) and correct == common
        # Extra bytes after the complete file are allowed: SimpleCode always
        # fills up its last sequence
        row["Success"] = correct == len(original)
        row["Status"] = "OK" if row["Success"] else "WRONG_OUTPUT"
        if row["Success"] and not row["Exact_match"]:
            row["Message"] = f"{len(decoded) - len(original)} extra bits at the end"
        elif len(decoded) < len(original):
            row["Message"] = "only part of the file was returned"

        unit = "y" if row["Model"] in TIME_MODELS else "x"
        folder = os.path.join(self.path, "decoded", row["Codec"], row["Model"])
        os.makedirs(folder, exist_ok=True)
        name = f"{row['Level']:g}{unit}_run{row['Run']}_{row['Status']}{self.extension}"
        self.uti._save_decoded(os.path.join(folder, name), decoded)

    def clean_work(self):
        """Delete what the codecs left behind, except the shared input."""
        keep = os.path.basename(self.shared_file)
        aeon = os.path.join(PATH_SOURCE, "Encodings", "DNA_Aeon", "data", "results")
        for name in os.listdir(PATH_WORK):
            path = os.path.join(PATH_WORK, name)
            if name in (keep, "output.txt", "lock"):
                continue
            # DNA_Aeon keeps every decoded file under the name of its input
            if os.path.exists(os.path.join(aeon, name)):
                os.remove(os.path.join(aeon, name))
            if os.path.isfile(path):
                os.remove(path)

    # ---- phases --------------------------------------------------------
    def prepare(self):
        os.chdir(PATH_SOURCE)
        sys.path.insert(0, PATH_SOURCE)
        # Codecs start "python" themselves, which has to be the same one
        os.environ["PATH"] = os.path.dirname(sys.executable) + os.pathsep + os.environ["PATH"]
        import utilities as uti

        self.uti = uti
        self.worker = codec_worker
        self.error_models = load_error_models()
        self.bits, _ = uti.np_data_to_binary_array(self.path_file)
        # Always the same name: RaptorCode stores it in the DNA, so another name
        # would give other DNA and other results for the same seed. Safe here,
        # because the codecs that use this file encode only once.
        path = os.path.join(PATH_WORK, "input" + self.extension)
        shutil.copyfile(self.path_file, path)
        self.shared_file = os.path.relpath(path, PATH_SOURCE)

    def out_of_time(self):
        if os.path.exists(os.path.join(self.path, "STOP")):
            self.stop_reason = "stopped by the user"
            return True
        if time.time() > self.deadline:
            self.stop_reason = f"time limit of {self.args.max_hours:g} hours reached"
            return True
        return False

    def mesa_is_fast_enough(self, codec):
        """MESA handles one sequence at a time, so measure its speed first"""
        s = self.settings
        known = s.setdefault("mesa_fast_enough", {})
        if codec in known:
            return known[codec]
        seqs = self.get_sequences_for_probe(codec)
        probe = (seqs * (200 // len(seqs) + 1))[:200]
        try:
            mesa_simulate(probe[:20], 100)  # warm-up
            start = time.time()
            mesa_simulate(probe, 100)
        except Exception as error:
            self.log(f"MESA is not available, left out for {codec}: {error}")
            return False
        minutes = (time.time() - start) / len(probe) * len(seqs) / 60
        known[codec] = minutes <= s["mesa_max_minutes"]
        self.save_settings()
        self.log(
            f"MESA for {codec}: about {minutes:.1f} min per run for"
            f" {len(seqs)} sequences" + ("" if known[codec] else ", left out")
        )
        return known[codec]

    def get_sequences_for_probe(self, codec):
        path = os.path.join(self.path, "encoded", codec + ".fasta")
        if not os.path.exists(path):
            raise RuntimeError("the codec could not encode the file")
        with open(path, encoding="utf-8") as file:
            return [line.strip() for line in file if not line.startswith(">")]

    def do_jobs(self, title, jobs):
        """Run a list of (codec, model, level, run). False if time ran out."""
        limit = self.settings["timeout"] * 60
        for i, (codec, model, level, run) in enumerate(jobs, 1):
            if any(row["Run"] == run for row in self.rows_of(codec, model, level)):
                continue  # already done before a --resume
            if self.out_of_time():
                return False
            name = f"[{title} {i}/{len(jobs)}] {codec} "
            name += "without errors" if model == NO_ERRORS else f"{model} {level:g}"
            name += " years" if model in TIME_MODELS else ""
            start = time.time()
            try:
                row = self.run_once(codec, model, level, run, limit)
                if self.needs_fewer_threads(row):
                    row = self.run_once(codec, model, level, run, limit)
            except Exception as error:
                self.log(f"{name}: the test script had a problem: {error!r}")
                self.clean_work()
                if model != "mesa":  # MESA runs can be repeated with --resume
                    self.add_row(Codec=codec, Model=model, Level=level, Run=run,
                                 Status="TEST_ERROR", Success=False,
                                 Exact_match=False, Message=repr(error))  # fmt: skip
                continue
            self.log(
                f"{name} -> {row['Status']} ({time.time() - start:.1f} s,"
                f" {row['Peak_memory_GB'] or 0:.1f} GB)"
            )
            if row["Note"]:
                self.log(f"  WARNING {codec}: {row['Note']}")
        return True

    def needs_fewer_threads(self, row):
        """
        If DNA_Aeon ran out of memory with many sequences at the same time, take
        back that run and go on with fewer. That changes only the speed.
        """
        if (
            row["Codec"] != "DNA_Aeon" or row["Status"] != "OUT_OF_MEMORY"
            or self.settings.get("aeon_threads", 0) <= AEON_SAFE_THREADS
        ):  # fmt: skip
            return False
        self.log(
            f"DNA_Aeon needed too much memory with {self.settings['aeon_threads']} sequences at"
            f" the same time. Repeating this run and going on with {AEON_SAFE_THREADS}"
        )
        self.settings["aeon_threads"] = AEON_SAFE_THREADS
        self.save_settings()
        set_aeon_threads(AEON_SAFE_THREADS)
        self.rows.remove(row)
        path = os.path.join(self.path, "results.csv")
        with open(path, encoding="utf-8", newline="") as file:
            lines = file.readlines()  # one line per run
        with open(path, "w", encoding="utf-8", newline="") as file:
            file.writelines(lines[:-1])
        return True

    def next_search_level(self, codec, model):
        """
        The middle between the last level where most runs worked and the first
        one where most failed. None if there is no such place or enough was tried.
        """
        points = []
        for level in [0] + self.levels(model, codec):
            rows = self.rows_of(codec, model if level else NO_ERRORS, level)
            if len(rows) >= self.settings["runs"]:
                points.append((level, sum(bool(row["Success"]) for row in rows) / len(rows)))
        added = {level for level, _ in points} - set(self.planned_levels(model)) - {0}
        if len(added) >= self.settings["search_steps"]:
            return None
        for (low, share_low), (high, share_high) in zip(points, points[1:]):
            if share_low >= 0.5 > share_high:
                return round((low + high) / 2, 6)
        return None

    def search_drop(self):
        """
        Extra levels around the place where the success rate drops, like a binary
        search. False if time ran out.
        """
        s = self.settings
        for step in range(1, s["search_steps"] + 1):
            before = len(self.rows)
            for codec in s["search"]:
                for model in [m for m in s["models"] if m != "mesa"]:
                    level = self.next_search_level(codec, model)
                    if level is None:
                        continue
                    self.log(f"Search {step}/{s['search_steps']}: {codec}, {model}, level {level:g}")
                    jobs = [(codec, model, level, run) for run in range(1, s["runs"] + 1)]
                    if not self.do_jobs(f"search {step}/{s['search_steps']},", jobs):
                        return False
            if step < s["search_steps"] and len(self.rows) > before:
                self.draw_in_between()
        return True

    def round_jobs(self, codec, run, models):
        """One run without errors, then low levels of all models, then higher ones"""
        levels = [
            (position, number, model, level)
            for number, model in enumerate(models)
            for position, level in enumerate(self.planned_levels(model))
        ]
        return [(codec, NO_ERRORS, 0, run)] + [
            (codec, model, level, run) for *_, model, level in sorted(levels)
        ]

    def run(self):
        s = self.settings
        self.deadline = time.time() + self.args.max_hours * 3600
        self.stop_reason = "finished"
        self.log(
            f"File: {s['file']} ({len(self.bits) // 8} bytes), seed {s['seed']},"
            f" {s['runs']} rounds, limits for every codec: {s['timeout']:g} minutes"
            f" per step, {s['max_memory_gb']:g} GB"
        )
        if s.get("aeon_threads"):
            with open(PATH_AEON_CONFIG) as file:
                threads = json.load(file)["general"]["threads"]
            self.log(f"DNA_Aeon decodes {threads} sequences at the same time")
        models = [m for m in s["models"] if m != "mesa"]
        for run in range(1, s["runs"] + 1):
            before = len(self.rows)
            for codec in s["codecs"]:
                if not self.do_jobs(f"round {run}/{s['runs']},", self.round_jobs(codec, run, models)):
                    return
            # MESA comes last, because it is slow and only a reference
            for codec in s["codecs"] if "mesa" in s["models"] and not self.args.no_mesa else []:
                if self.out_of_time():
                    return
                if self.mesa_is_fast_enough(codec) and not self.do_jobs(
                    f"round {run}/{s['runs']}, MESA", self.round_jobs(codec, run, ["mesa"])
                ):
                    return
            self.log(f"Round {run} of {s['runs']} is complete")
            if (run < s["runs"] or s.get("search")) and len(self.rows) > before:
                self.draw_in_between()
        if s.get("search"):
            self.search_drop()

    def draw_in_between(self):
        """Graphs after a round. In a process of its own, so that a problem with
        the graphs can't disturb the test."""
        try:
            subprocess.run(
                [sys.executable, os.path.abspath(__file__), "--plot-only",
                 "--resume", os.path.basename(self.path)]
                + (["--strict"] if self.args.strict else []),
                stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=900,
            )  # fmt: skip
        except Exception as error:
            self.log(f"The graphs could not be drawn yet: {error!r}")

    def use_complete_rounds(self):
        """
        Keep only runs of complete rounds for the tables and graphs, so that all
        codecs have the same number of runs. results.csv is not changed.
        """
        self.rounds_shown = None
        if not self.settings.get("rounds"):
            return  # an older test
        if self.settings.get("show_all_runs"):  # e.g. a test that reuses older runs
            self.rounds_shown = self.settings["runs"]
            return
        needed = {
            job[:3] for codec in self.settings["codecs"]
            for job in self.round_jobs(codec, 0, [m for m in self.settings["models"] if m != "mesa"])
        }  # fmt: skip
        complete = 0
        while needed <= {
            (r["Codec"], r["Model"], r["Level"]) for r in self.rows if r["Run"] == complete + 1
        }:
            complete += 1
        self.rounds_shown = complete
        if complete:
            self.rows = [r for r in self.rows if r["Run"] <= complete]


# ------------------------------------------------------------------ tables --
def summarize(test, strict):
    """One dictionary per codec, model, and level, including level 0"""
    key = "Exact_match" if strict else "Success"
    summary = []
    for codec in test.settings["codecs"]:
        zero = test.rows_of(codec, NO_ERRORS)
        for model in test.settings["models"]:
            for level in [0] + list(test.levels(model)):
                if not test.rows_of(codec, model):
                    continue
                rows = zero if level == 0 else test.rows_of(codec, model, level)
                if not rows:
                    continue
                statuses = [row["Status"] for row in rows]
                ratios = [
                    row["Base_error_ratio"] for row in rows
                    if row["Base_error_ratio"] is not None
                ]  # fmt: skip
                correct = [
                    row["Correct_bits_percent"] for row in rows
                    if row["Correct_bits_percent"] is not None
                ]  # fmt: skip
                summary.append({
                    "Codec": codec,
                    "Model": model,
                    "Level": level,
                    "Runs": len(rows),
                    "Successes": sum(bool(row[key]) for row in rows),
                    "Success_rate": 100 * sum(bool(row[key]) for row in rows) / len(rows),
                    "Base_error_ratio": (
                        sum(ratios) / len(ratios) if ratios else expected_ratio(model, level)
                    ),
                    "Mean_correct_bits_percent": (
                        sum(correct) / len(correct) if correct else None
                    ),
                    "Stopped": sum(x in STOPPED for x in statuses),
                    "Statuses": ", ".join(
                        f"{statuses.count(x)}x {x}" for x in dict.fromkeys(statuses)
                    ),
                    "All_skipped": set(statuses) == {"SKIPPED"},
                })
    return summary


def expected_ratio(model, level):
    """Planned error ratio, for levels that were skipped or couldn't start"""
    if model in TIME_MODELS:
        return 1 - math.exp(-3.17e-7 * level * 12)
    return 0.0359 * level


def write_tables(test, summary):
    with open(os.path.join(test.path, "summary.csv"), "w", encoding="utf-8", newline="") as file:
        writer = csv.DictWriter(file, list(summary[0]))
        writer.writeheader()
        writer.writerows(summary)

    lines = []
    for codec in test.settings["codecs"]:
        for model in test.settings["models"]:
            points = [p for p in summary if (p["Codec"], p["Model"]) == (codec, model)]
            if not points:
                continue
            failed = [p for p in points if p["Success_rate"] < 100]
            first = failed[0] if failed else None
            message = ""
            if first:
                rows = test.rows_of(codec, NO_ERRORS if first["Level"] == 0 else model, first["Level"])
                message = next((r["Message"] for r in rows if r["Status"] != "OK"), "")
            model_rows = test.rows_of(codec, NO_ERRORS) + test.rows_of(codec, model)
            number = lambda *names: sum(row["Status"] in names for row in model_rows)
            peaks = [row["Peak_memory_GB"] for row in model_rows if row.get("Peak_memory_GB")]
            lines.append({
                "Codec": codec,
                "Model": model,
                "First_level_with_a_failure": first["Level"] if first else "never failed",
                "Unit": "years" if model in TIME_MODELS else "multiplier",
                "Base_error_ratio": first["Base_error_ratio"] if first else "",
                "Success_rate_there": first["Success_rate"] if first else "",
                "Statuses_there": first["Statuses"] if first else "",
                "First_message": message,
                "First_level_where_all_failed": next(
                    (p["Level"] for p in points if p["Success_rate"] == 0), "none"
                ),
                "Runs_with_and_without_errors": len(model_rows),
                "Recovered": number("OK"),
                "Decoding_failures": number("WRONG_OUTPUT", "DECODE_CRASHED", "NO_OUTPUT"),
                "Encoding_failures": number("ENCODE_FAILED"),
                "Stopped_by_time_limit": number("TIMEOUT"),
                "Stopped_by_memory_limit": number("OUT_OF_MEMORY"),
                "Not_run": number("SKIPPED", "TEST_ERROR"),
                "Highest_memory_GB": max(peaks) if peaks else "",
            })
    with open(os.path.join(test.path, "failures.csv"), "w", encoding="utf-8", newline="") as file:
        writer = csv.DictWriter(file, list(lines[0]))
        writer.writeheader()
        writer.writerows(lines)
    return lines


# --------------------------------------------- how much of the file is left --
PIECE = 8  # bytes in a row that have to match, so that chance matches don't count


def recovered_percent(original, decoded):
    """
    Percentage of the original file that is still in the decoded file, in the
    right order. Pieces may have moved: some codecs lose a few bytes, and then
    everything after them sits earlier in the file. A comparison of byte 1 with
    byte 1, byte 2 with byte 2 and so on would call all of that wrong.
    """
    if min(len(original), len(decoded)) < PIECE:
        return 0.0
    if len(original) <= 5000:  # exact, but too slow for big files
        matcher = difflib.SequenceMatcher(
            None, original.tobytes(), decoded.tobytes(), autojunk=False
        )
        same = sum(b.size for b in matcher.get_matching_blocks() if b.size >= PIECE)
        return 100 * same / len(original)

    def pieces(data):  # every PIECE bytes in a row, as one number
        number = len(data) - PIECE + 1
        values = np.zeros(number, np.uint64)
        for i in range(PIECE):
            values = (values << np.uint64(8)) | data[i : number + i].astype(np.uint64)
        return values

    # Where in the original is each piece of the decoded file? Pieces that occur
    # several times in the original are left out, their place is not clear.
    known, places, counts = np.unique(
        pieces(original), return_index=True, return_counts=True
    )
    decoded_pieces = pieces(decoded)
    index = np.minimum(np.searchsorted(known, decoded_pieces), len(known) - 1)
    found = (known[index] == decoded_pieces) & (counts[index] == 1)
    in_decoded, in_original = np.nonzero(found)[0], places[index[found]]
    if len(in_decoded) == 0:
        return 0.0
    # Neighbouring pieces form blocks: (start, end) in the original
    breaks = np.nonzero((np.diff(in_decoded) != 1) | (np.diff(in_original) != 1))[0] + 1
    firsts, lasts = np.r_[0, breaks], np.r_[breaks, len(in_decoded)] - 1
    blocks = [(int(in_original[a]), int(in_original[b]) + PIECE) for a, b in zip(firsts, lasts)]
    # The largest set of blocks that are in the right order. tree is a Fenwick
    # tree: it finds the best set that ends before a given start quickly.
    starts = sorted({start for start, _ in blocks})
    tree = [(0, -1)] * (len(starts) + 1)
    previous, best = [], (0, -1)
    for number, (start, end) in enumerate(blocks):
        position = bisect.bisect_left(starts, start)
        before, i = (0, -1), position
        while i > 0:
            before = max(before, tree[i])
            i -= i & -i
        previous.append(before[1])
        here = (before[0] + end - start, number)
        best = max(best, here)
        i = position + 1
        while i <= len(starts):
            tree[i] = max(tree[i], here)
            i += i & -i
    covered, number = np.zeros(len(original), bool), best[1]
    while number >= 0:
        covered[slice(*blocks[number])] = True
        number = previous[number]
    return 100 * float(covered.mean())


def summarize_times(test, summary):
    """
    Like summarize(), but with the average decoding time in seconds. Only runs
    that returned a file count, because a crash after a moment would look fast.
    """
    result = []
    for point in summary:
        model = NO_ERRORS if point["Level"] == 0 else point["Model"]
        times = [
            row["Decode_s"] for row in test.rows_of(point["Codec"], model, point["Level"])
            if row["Status"] in ("OK", "WRONG_OUTPUT")
        ]  # fmt: skip
        result.append({
            **point, "Runs": len(times), "Shares": times, "Stopped": 0,
            "Success_rate": sum(times) / len(times) if times else None,
        })  # fmt: skip
    return result


def summarize_recovered(test, summary):
    """
    Like summarize(), but with the recovered share of the file instead of the
    success rate. Uses the saved decoded files and writes recovered.csv. Runs
    without a decoded file count as 0 %. Levels that were not run are left out.
    """
    original = np.fromfile(test.path_file, np.uint8)
    table, values = [], {}
    for row in test.rows:
        if row["Status"] in ("SKIPPED", "TEST_ERROR"):
            continue
        content = same_place = 0.0
        if row["Success"]:
            content = same_place = 100.0
        elif row["Status"] == "WRONG_OUTPUT":
            unit = "y" if row["Model"] in TIME_MODELS else "x"
            path = os.path.join(
                test.path, "decoded", row["Codec"], row["Model"],
                f"{row['Level']:g}{unit}_run{row['Run']}_{row['Status']}{test.extension}",
            )  # fmt: skip
            if not os.path.exists(path):
                test.log(f"Decoded file is missing, not in recovered.csv: {path}")
                continue
            decoded = np.fromfile(path, np.uint8)
            common = min(len(original), len(decoded))
            content = recovered_percent(original, decoded)
            same_place = 100 * float((original[:common] == decoded[:common]).sum()) / len(original)
        has_file = row["Status"] in ("OK", "WRONG_OUTPUT")
        values.setdefault((row["Codec"], row["Model"], row["Level"]), []).append((content, has_file))
        table.append({
            "Codec": row["Codec"], "Model": row["Model"], "Level": row["Level"],
            "Run": row["Run"], "Status": row["Status"],
            "Base_error_ratio": row["Base_error_ratio"],
            "Recovered_percent": round(content, 3),
            "Bytes_correct_at_same_place_percent": round(same_place, 3),
        })  # fmt: skip
    with open(os.path.join(test.path, "recovered.csv"), "w", encoding="utf-8", newline="") as file:
        writer = csv.DictWriter(file, list(table[0]))
        writer.writeheader()
        writer.writerows(table)
    result = []
    for point in summary:
        model = NO_ERRORS if point["Level"] == 0 else point["Model"]
        runs = values.get((point["Codec"], model, point["Level"]))
        if runs:
            shares = [share for share, _ in runs]
            result.append({
                **point, "Runs": len(runs), "Success_rate": sum(shares) / len(shares),
                "Shares": shares, "No_file": not any(has_file for _, has_file in runs),
            })  # fmt: skip
    return result


# ------------------------------------------------------------------ graphs --
# Fixed color and marker per codec and per model, so that they mean the same in
# every graph
CODEC_STYLE = {
    "SimpleCode": ("#257de0", "circle"),
    "RepetitionCode": ("#f47230", "square"),
    "XORBasedCode": ("#00b894", "diamond"),
    "RaptorCode": ("#f2a600", "triangle-up"),
    "DNA_Aeon": ("#ee7fac", "x"),
}
MODEL_STYLE = {
    "original": ("#257de0", "circle", "Original"),
    "ts_tv": ("#f47230", "square", "Transitions 2:1"),
    "markov": ("#00b894", "diamond", "Markov (time)"),
    "mesa": ("#f2a600", "triangle-up", "MESA storage"),
    "uniform": ("#ee7fac", "x", "Uniform"),
}
# Colors of the website (Plotly's "Set2"), for the overview with all graphs
WEBSITE_COLORS = {
    "DNA_Aeon": "#66c2a5",
    "LTCode": "#fc8d62",
    "OnlineCode": "#8da0cb",
    "RaptorCode": "#e78ac3",
    "RepetitionCode": "#a6d854",
    "SimpleCode": "#ffd92f",
    "The2DCode": "#e5c494",
    "XORBasedCode": "#b3b3b3",
}
ROW_TITLES = {
    "original": "Original error simulation",
    "ts_tv": "2:1 transitions",
    "markov": "Markov (time)",
    "mesa": "MESA storage (time)",
    "uniform": "Uniform",
}
ZERO_YEARS = 0.3  # where "0 years" is drawn on the logarithmic axis
RUNS_NOTE = ""  # number of runs per point, set by build_figures()
LINE_SHIFT = 1.2  # lines with equal values are drawn this far apart (in %)


def style_of(names):
    """{name: (color, marker, label)} for codecs"""
    spare = ["#008a17", "#6a4ce2", "#ec4647"]
    return {
        name: (*CODEC_STYLE.get(name, (spare[i % 3], "cross")), name)
        for i, name in enumerate(names)
    }


def line_chart(title, lines, x_key, runs, shown_max=None):
    """
    lines: [(points, (color, marker, label))]. Dashed lines with markers, like
    the graphs on the website. A hollow marker is a level that was not run.
    """
    import plotly.graph_objects as go

    figure = go.Figure()
    extra_runs = False
    for i, (points, (color, marker, label)) in enumerate(lines):
        shift = (i - (len(lines) - 1) / 2) * LINE_SHIFT
        x = [
            (p["Level"] or ZERO_YEARS) if x_key == "Level" else p["Base_error_ratio"]
            for p in points
        ]
        counts = [
            f"n={p['Runs']}" if p["Runs"] != runs and p["Level"] and not p["All_skipped"] else ""
            for p in points
        ]
        extra_runs |= any(counts)
        figure.add_trace(go.Scatter(
            x=x,
            y=[p["Success_rate"] + shift for p in points],
            name=label,
            mode="lines+markers+text",
            text=counts,
            textposition="middle right",
            textfont={"size": 10, "color": "#666666"},
            line={"color": color, "width": 2, "dash": "dash"},
            marker={
                "size": 9,
                "symbol": [
                    "hourglass" if p["Stopped"] else marker + "-open" if p["All_skipped"] else marker
                    for p in points
                ],
                "color": color,
                "line": {"width": 2 if any(p["All_skipped"] for p in points) else 0, "color": color},
            },
            customdata=[
                [p["Level"], p["Successes"], p["Runs"], p["Statuses"], p["Base_error_ratio"]]
                for p in points
            ],
            hovertemplate=(
                "<b>" + label + "</b><br>%{customdata[1]} of %{customdata[2]} runs"
                " succeeded<br>%{customdata[3]}<br>"
                + ("%{customdata[0]:,} years" if x_key == "Level" else "Level %{customdata[0]}")
                + "<br>Base error ratio %{customdata[4]:.5f}<extra></extra>"
            ),
        ))  # fmt: skip

    note = RUNS_NOTE
    if extra_runs:
        note += ", unless marked with n"
    if len(lines) > 1:
        note += ". Lines are slightly shifted so that they don't hide each other"
    if any(p["All_skipped"] for points, _ in lines for p in points):
        note += ".<br>Hollow: not run, because the codec had already failed"
    if any(p["Stopped"] for points, _ in lines for p in points):
        note += ".<br>Hourglass: at least one run was stopped by the time or memory limit (counts as failed)"
    margin = 4 + LINE_SHIFT * len(lines) / 2
    figure.update_layout(
        template="simple_white",
        title={"text": title, "font": {"size": 17, "color": "#191919"}},
        font={"color": "#191919", "size": 13},
        showlegend=len(lines) > 1,
        legend={"orientation": "h", "y": -0.24, "yanchor": "top", "x": 0},
        margin={"l": 70, "r": 30, "t": 60, "b": 160},
        width=900,
        height=500,
    )
    figure.add_annotation(
        text=note, x=0, y=-0.42, xref="paper", yref="paper", showarrow=False,
        xanchor="left", yanchor="top", align="left", font={"size": 11, "color": "#666666"},
    )  # fmt: skip
    figure.update_yaxes(
        title="Success rate (%)", range=[-margin, 100 + margin],
        tickvals=[0, 25, 50, 75, 100], showgrid=True, gridcolor="#e6e6e6",
    )  # fmt: skip
    figure.update_xaxes(showgrid=True, gridcolor="#e6e6e6")
    if x_key == "Level":
        largest = max(p["Level"] for points, _ in lines for p in points) or 1
        ticks = [10**i for i in range(0, 8) if 10**i <= largest * 1.5]
        figure.update_xaxes(
            title="Storage time in years (logarithmic)", type="log",
            tickvals=[ZERO_YEARS] + ticks, ticktext=["0"] + [f"{t:,}" for t in ticks],
            range=[math.log10(ZERO_YEARS) - 0.15, math.log10(largest) + 0.15],
        )  # fmt: skip
    else:
        largest = shown_max or max(
            p["Base_error_ratio"] for points, _ in lines for p in points
        )
        figure.update_xaxes(
            title="Base error ratio (errors per base)",
            range=[-0.02 * largest, 1.04 * largest],
        )
    return figure


Y_TITLES = {
    "success": "Success rate (%)",
    "recovered": "File recovered (%)",
    "time": "Decoding time (s, log.)",
}
FIGURE_TITLES = {
    "success": "Comparison of error models",
    "recovered": "Recovered share of the file",
    "time": "Decoding time",
}


def missing_text(test, codec, model):
    """Why a graph of the overview is empty"""
    if model == "mesa" and test.settings.get("mesa_fast_enough", {}).get(codec) is False:
        return "Left out:<br>MESA takes too long<br>for this codec"
    statuses = [row["Status"] for row in test.rows_of(codec, NO_ERRORS)]
    if statuses and "OK" not in statuses:
        return f"Not tested with errors.<br>Without errors:<br>{len(statuses)}x {statuses[0]}"
    return "No results"


def years_at(summary, error):
    """Storage time with this base error, read off the measured points (for the axis range only)"""
    points = [(0, 0)] + sorted({(p["Level"], p["Base_error_ratio"]) for p in summary
                                if p["Model"] == "markov" and p["Level"] and p["Base_error_ratio"]})  # fmt: skip
    for (year_1, error_1), (year_2, error_2) in zip(points, points[1:]):
        if error_1 <= error <= error_2 and error_2 > error_1:
            return year_1 + (year_2 - year_1) * (error - error_1) / (error_2 - error_1)
    return points[-1][0]


def comparison_figure(test, summary, shown_max=None, kind="success", linear_time=False):
    """
    Overview: one row per error model. The first graph of a row shows all
    codecs, the others one codec each. kind is "success", "recovered" (share of
    the file; summary is from summarize_recovered()), or "time" (decoding time;
    summary is from summarize_times()). linear_time draws the storage time on a
    linear axis that covers the same range of errors as the other rows.
    """
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots

    recovered, timed = kind == "recovered", kind == "time"
    codecs, models = test.settings["codecs"], test.settings["models"]
    runs = test.settings["runs"] if test.rounds_shown is None else max(test.rounds_shown, 1)
    shared = 1 if len(codecs) > 1 else 0  # with one codec, "All codecs" is not needed
    largest_error = max((p["Base_error_ratio"] for p in summary), default=0) or 1
    largest_year = max([p["Level"] for p in summary if p["Model"] in TIME_MODELS] + [1])
    ticks = [t for t in (1, 10, 100, 1000, 10000, 100000) if t <= largest_year * 1.5]
    tick_names = [f"{t // 1000}k" if t >= 1000 else str(t) for t in ticks]
    shown_years = (years_at(summary, shown_max) if shown_max else 0) or largest_year

    def x_of(p, time_axis):
        if not time_axis:
            return p["Base_error_ratio"]
        return p["Level"] if linear_time else p["Level"] or ZERO_YEARS

    figure = make_subplots(
        rows=len(models), cols=len(codecs) + shared,
        column_titles=["<b>All codecs</b>"] * shared + [f"<b>{c}</b>" for c in codecs],
        horizontal_spacing=0.02, vertical_spacing=0.3 / len(models),
    )  # fmt: skip

    def add(row, col, codec, points, time_axis, shift):
        color = WEBSITE_COLORS.get(codec, "#666666")
        single = col > shared
        if (recovered or timed) and single:  # every single run as a small pale dot
            dots = [
                (x_of(p, time_axis), share)
                for p in points for share in p["Shares"]
            ]  # fmt: skip
            figure.add_trace(go.Scatter(
                x=[x for x, _ in dots], y=[y for _, y in dots], mode="markers",
                marker={"size": 5, "color": color, "opacity": 0.45},
                showlegend=False, hoverinfo="skip",
            ), row=row, col=col)  # fmt: skip
        figure.add_trace(go.Scatter(
            x=[x_of(p, time_axis) for p in points],
            y=[
                None if p["Success_rate"] is None else p["Success_rate"] + (0 if timed else shift)
                for p in points
            ],
            name=codec, legendgroup=codec, showlegend=False,
            mode="lines+markers+text" if single else "lines+markers",
            text=[
                f"n={p['Runs']}" if p["Runs"] != runs and p["Level"] and not p["All_skipped"] else ""
                for p in points
            ],
            textposition=["top center" if p["Success_rate"] == 0 else "middle right" for p in points],
            textfont={"size": 10, "color": "#666666"}, cliponaxis=False if not shown_max else None,
            line={"color": color, "width": 2, "dash": "dash"},
            marker={
                "size": 8, "color": color,
                "symbol": [
                    "hourglass" if p["Stopped"] else "x" if p.get("No_file") else "circle-open" if p["All_skipped"] else "circle"
                    for p in points
                ],
                "line": {"width": 2 if any(p["All_skipped"] for p in points) else 0, "color": color},
            },
            customdata=[[p["Level"], p["Successes"], p["Runs"], p["Statuses"], p["Base_error_ratio"]]
                        for p in points],
            hovertemplate=(
                "<b>" + codec + "</b><br>"
                + ("%{y:.2f} % recovered on average<br>" if recovered else "")
                + ("%{y:.2f} seconds on average<br>" if timed else "")
                + "%{customdata[1]} of %{customdata[2]} runs"
                + (" counted" if timed else " succeeded") + "<br>%{customdata[3]}<br>"
                + ("%{customdata[0]:,} years" if time_axis else "Level %{customdata[0]}")
                + "<br>Base error ratio %{customdata[4]:.5f}<extra></extra>"
            ),
        ), row=row, col=col)  # fmt: skip

    for row, model in enumerate(models, 1):
        time_axis = model in TIME_MODELS
        for col in range(1, len(codecs) + shared + 1):
            if time_axis and linear_time:
                figure.update_xaxes(
                    range=[-0.05 * shown_years, 1.08 * shown_years], nticks=7, tickformat="~s",
                    title_text="Storage time (years)", row=row, col=col,
                )  # fmt: skip
            elif time_axis:
                figure.update_xaxes(
                    type="log", tickvals=[ZERO_YEARS] + ticks, ticktext=["0"] + tick_names,
                    range=[math.log10(ZERO_YEARS) - 0.25, math.log10(largest_year) + 0.35],
                    title_text="Storage time (years, log.)", row=row, col=col,
                )  # fmt: skip
            else:
                largest = shown_max or largest_error
                figure.update_xaxes(
                    range=[-0.05 * largest, 1.08 * largest], nticks=7 if linear_time else 5,
                    dtick=0.02 if linear_time and 0.05 < largest < 0.15 else None,
                    title_text="Base error ratio", row=row, col=col,
                )  # fmt: skip
        for i, codec in enumerate(codecs):
            points = [p for p in summary if p["Codec"] == codec and p["Model"] == model]
            if points:
                shift = (i - (len(codecs) - 1) / 2) * LINE_SHIFT
                if shared:
                    add(row, 1, codec, points, time_axis, shift)
                add(row, i + 1 + shared, codec, points, time_axis, 0)
                if timed and not any(p["Level"] and p["Runs"] for p in points):
                    number = (row - 1) * (len(codecs) + shared) + i + 1 + shared
                    figure.add_annotation(
                        text="No run with errors<br>returned a file", x=0.5, y=0.5,
                        xref=f"x{number if number > 1 else ''} domain", yref=f"y{number if number > 1 else ''} domain",
                        showarrow=False, font={"size": 12, "color": "#666666"},
                    )  # fmt: skip
                if recovered and not any(p["Level"] for p in points):
                    number = (row - 1) * (len(codecs) + shared) + i + 1 + shared
                    figure.add_annotation(
                        text="Not run with errors,<br>because it already failed<br>without errors",
                        x=0.5, y=0.5, xref=f"x{number if number > 1 else ''} domain", yref=f"y{number if number > 1 else ''} domain",
                        showarrow=False, font={"size": 12, "color": "#666666"},
                    )  # fmt: skip
            else:
                # An invisible point, so that the empty graph keeps its axes
                figure.add_trace(go.Scatter(x=[None], y=[None], showlegend=False), row=row, col=i + 1 + shared)
                number = (row - 1) * (len(codecs) + shared) + i + 1 + shared
                figure.add_annotation(
                    text=missing_text(test, codec, model), x=0.5, y=0.5,
                    xref=f"x{number if number > 1 else ''} domain", yref=f"y{number if number > 1 else ''} domain",
                    showarrow=False, font={"size": 12, "color": "#666666"},
                )  # fmt: skip
        figure.update_yaxes(
            title_text=f"<b>{ROW_TITLES[model]}</b><br>{Y_TITLES[kind]}", row=row, col=1
        )
    # The legend has its own lines, so that codecs without results are listed too
    for codec in codecs:
        figure.add_trace(go.Scatter(
            x=[None], y=[None], name=codec, legendgroup=codec, mode="lines+markers",
            line={"color": WEBSITE_COLORS.get(codec, "#666666"), "width": 2, "dash": "dash"},
            marker={"size": 8},
        ), row=1, col=1)  # fmt: skip

    figure.update_xaxes(showgrid=True, gridcolor="#e6e6e6", title_font={"size": 12}, title_standoff=6)
    figure.update_yaxes(
        range=[-8, 108], tickvals=[0, 25, 50, 75, 100], showgrid=True, gridcolor="#e6e6e6"
    )
    if timed:
        values = [t for p in summary for t in p["Shares"]] or [1]
        low, high = math.floor(math.log10(max(min(values), 0.001))), math.log10(max(values))
        names = {-3: "0.001", -2: "0.01", -1: "0.1", 0: "1", 1: "10", 2: "100", 3: "1,000", 4: "10,000"}
        figure.update_yaxes(
            type="log", range=[low - 0.1, high + 0.3],
            tickvals=[10.0**i for i in names], ticktext=list(names.values()),
        )
    for col in range(2, len(codecs) + shared + 1):
        figure.update_yaxes(showticklabels=False, col=col)
    # more lines in the note
    extra = 20 * (linear_time + bool(timed and test.settings.get("time_note")))
    height = 270 * len(models) + (260 if recovered else 230 if timed else 190) + extra
    figure.update_layout(
        template="simple_white",
        title={
            "text": FIGURE_TITLES[kind]
            + f" – {test.settings['file']}"
            + (" – low error rates" if shown_max else ""),
            "font": {"size": 20}, "x": 0.01, "y": 1 - 25 / height, "yanchor": "middle",
        },
        font={"color": "#191919", "size": 12},
        legend={"orientation": "h", "x": 0, "y": 1 + 55 / (270 * len(models)), "yanchor": "bottom",
                "font": {"size": 14}},
        margin={"l": 90, "r": 20, "t": 120, "b": (140 if recovered else 110 if timed else 85) + extra},
        width=max(300 * (len(codecs) + shared) + 110, 1000), height=height,
    )  # fmt: skip
    note = RUNS_NOTE + ", unless marked with n."
    if shared and not timed:
        note += " In the first column, lines are slightly shifted so that they don't hide each other."
    if any(p["All_skipped"] for p in summary):
        note += " Hollow: not run, because the codec had already failed."
    if any(p["Stopped"] for p in summary):
        note += "<br>Hourglass: at least one run was stopped by the time or memory limit. It counts as 0 %."
    if timed:
        note += (
            "<br>Lines: average of the runs. Pale dots: single runs. Only runs that returned"
            " a file count (right or wrong), because a crash would look fast."
        )
        if test.settings.get("time_note"):
            note += "<br>" + test.settings["time_note"]
    if recovered:
        note += (
            "<br>Lines: average of the runs. Pale dots: single runs. x: no run returned a file."
            " Runs that returned no file count as 0 %."
            f"<br>Recovered: pieces of at least {PIECE} bytes that are still there in the right"
            " order, even if they have moved."
        )
    if linear_time:
        note += (
            f"<br>Storage time is drawn linearly: {float(f'{shown_years:.2g}'):,.0f} years are about"
            f" {shown_max or largest_error:.2f} errors per base, so all rows cover the same range."
        )
    figure.add_annotation(
        align="left", text=note, x=0, y=-50 / (270 * len(models)), xref="paper", yref="paper", showarrow=False,
        xanchor="left", yanchor="top", font={"size": 12, "color": "#666666"},
    )  # fmt: skip
    return figure


# (label, color, statuses), from bottom to top in the graph
REASONS = [
    ("Recovered", "#1baf7a", ("OK",)),
    ("Wrong output", "#2a78d6", ("WRONG_OUTPUT",)),
    ("Crashed or no output", "#eda100", ("DECODE_CRASHED", "NO_OUTPUT", "ENCODE_FAILED")),
    ("Stopped: time limit", "#4a3aa7", ("TIMEOUT",)),
    ("Stopped: memory limit", "#e34948", ("OUT_OF_MEMORY",)),
    ("Not run", "#c8c8c8", ("SKIPPED", "TEST_ERROR")),
]


def reasons_figure(test):
    """Overview in the same layout: how the runs ended, as stacked bars"""
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots

    codecs, models = test.settings["codecs"], test.settings["models"]
    groups = ([codecs] if len(codecs) > 1 else []) + [[c] for c in codecs]
    figure = make_subplots(
        rows=len(models), cols=len(groups),
        column_titles=[f"<b>{'All codecs' if len(g) > 1 else g[0]}</b>" for g in groups],
        horizontal_spacing=0.02, vertical_spacing=0.3 / len(models),
    )  # fmt: skip
    for row, model in enumerate(models, 1):
        for col, group in enumerate(groups, 1):
            # Levels that were added for one codec are only in its own graph
            levels = [0] + list(
                test.levels(model, group[0]) if len(group) == 1 else test.planned_levels(model)
            )
            names = [f"{x / 1000:g}k" if x >= 1000 else f"{x:g}" for x in levels]
            statuses = [
                [r["Status"] for c in group for r in test.rows_of(c, model if x else NO_ERRORS, x)]
                for x in levels
            ]
            for label, color, members in REASONS:
                counts = [sum(x in members for x in found) for found in statuses]
                figure.add_trace(go.Bar(
                    x=names, y=[100 * n / len(f) if f else 0 for n, f in zip(counts, statuses)],
                    name=label, legendgroup=label, showlegend=False, marker_color=color,
                    marker_line={"color": "white", "width": 1},
                    customdata=[[n, len(f)] for n, f in zip(counts, statuses)],
                    hovertemplate="<b>" + label + "</b><br>%{customdata[0]} of %{customdata[1]}"
                    " runs<br>Level %{x}<extra></extra>",
                ), row=row, col=col)  # fmt: skip
        figure.update_xaxes(
            type="category", tickangle=-60, tickfont={"size": 10}, dtick=1,
            title_text="Storage time (years)" if model in TIME_MODELS else "Error level (multiplier)",
            row=row,
        )  # fmt: skip
        figure.update_yaxes(title_text=f"<b>{ROW_TITLES[model]}</b><br>Runs (%)", row=row, col=1)
    for label, color, members in REASONS:
        if any(r["Status"] in members for r in test.rows):
            figure.add_trace(go.Bar(
                x=[None], y=[None], name=label, legendgroup=label, marker_color=color,
            ), row=1, col=1)  # fmt: skip
    figure.update_xaxes(title_font={"size": 12}, title_standoff=6)
    figure.update_yaxes(range=[0, 101], tickvals=[0, 25, 50, 75, 100], showgrid=True, gridcolor="#e6e6e6")
    for col in range(2, len(groups) + 1):
        figure.update_yaxes(showticklabels=False, col=col)
    height = 270 * len(models) + 210
    figure.update_layout(
        template="simple_white", barmode="stack", bargap=0.15,
        title={"text": f"How the runs ended – {test.settings['file']}", "font": {"size": 20},
               "x": 0.01, "y": 1 - 25 / height, "yanchor": "middle"},
        font={"color": "#191919", "size": 12},
        legend={"orientation": "h", "x": 0, "y": 1 + 55 / (270 * len(models)), "yanchor": "bottom",
                "font": {"size": 14}, "traceorder": "normal"},
        margin={"l": 90, "r": 20, "t": 120, "b": 90},
        width=max(300 * len(groups) + 110, 1000), height=height,
    )  # fmt: skip
    figure.add_annotation(
        text=RUNS_NOTE + (" (fewer if a run is missing)" if test.settings.get("show_all_runs") else "")
        + ". Stopped runs did not finish within the limits of this test. They don't"
        " show that the codec can't correct the errors.",
        x=0, y=-65 / (270 * len(models)), xref="paper", yref="paper", showarrow=False,
        xanchor="left", yanchor="top", align="left", font={"size": 12, "color": "#666666"},
    )  # fmt: skip
    return figure


def runs_note(test):
    runs = test.settings["runs"]
    if test.rounds_shown is None:  # an older test
        return f"{runs} run{'s' if runs > 1 else ''} per point (without errors: 1, DNA_Aeon {max(runs, 3)})"
    if test.settings.get("show_all_runs"):
        return f"{runs} runs per point"
    if test.rounds_shown == 0:
        return "Incomplete: the first round is not finished, so some levels are missing. 1 run per point"
    return f"{test.rounds_shown} run{'s' if test.rounds_shown > 1 else ''} per point for every codec"


def build_figures(test, summary):
    global RUNS_NOTE
    RUNS_NOTE = runs_note(test)
    runs = test.settings["runs"] if test.rounds_shown is None else max(test.rounds_shown, 1)
    codecs = [c for c in test.settings["codecs"] if any(p["Codec"] == c for p in summary)]
    models = test.settings["models"]
    name = test.settings["file"]
    codec_style = style_of(codecs)

    def points(codec, model):
        return [p for p in summary if p["Codec"] == codec and p["Model"] == model]

    # Overview with all graphs in rows
    figures = {"comparison": comparison_figure(test, summary)}
    if max(p["Base_error_ratio"] for p in summary) > 0.03:
        figures["comparison_low_errors"] = comparison_figure(test, summary, 0.02)

    recovered = summarize_recovered(test, summary)
    if recovered:
        figures["recovered"] = comparison_figure(test, recovered, kind="recovered")
        if "comparison_low_errors" in figures:
            figures["recovered_low_errors"] = comparison_figure(test, recovered, 0.02, "recovered")

    times = summarize_times(test, summary)
    if any(p["Runs"] for p in times):
        figures["decoding_time"] = comparison_figure(test, times, kind="time")
        if "comparison_low_errors" in figures:
            figures["decoding_time_low_errors"] = comparison_figure(test, times, 0.02, "time")
    figures["failure_reasons"] = reasons_figure(test)

    # The same overviews with a linear time axis, comparable to the error axes
    if "markov" in models:
        for key, data, kind in (
            ("comparison", summary, "success"), ("recovered", recovered, "recovered"),
            ("decoding_time", times, "time"),
        ):  # fmt: skip
            for suffix, shown_max in (("", None), ("_low_errors", 0.02)):
                if key + suffix in figures:
                    figures[key + suffix + "_linear_time"] = comparison_figure(
                        test, data, shown_max, kind, linear_time=True
                    )

    def error_figures(key, title, lines):
        if not lines:
            return
        figures[key] = line_chart(title, lines, "Base_error_ratio", runs)
        # Most codecs fail within the first fifth of the range
        largest = max(p["Base_error_ratio"] for pts, _ in lines for p in pts)
        if largest > 0.03:
            figures[key + "_low_errors"] = line_chart(
                title + " – low error rates", lines, "Base_error_ratio", runs, 0.02
            )

    # 1. Per error model: all codecs
    for model in models:
        lines = [(points(c, model), codec_style[c]) for c in codecs if points(c, model)]
        error_figures(f"error_model_{model}", f"{MODEL_STYLE[model][2]} – {name}", lines)
    # 2. Per codec: all error models
    for codec in codecs:
        lines = [(points(codec, m), MODEL_STYLE[m]) for m in models if points(codec, m)]
        error_figures(f"error_codec_{codec}", f"{codec} – {name}", lines)
    # 3. Time: all codecs
    for model in [m for m in models if m in TIME_MODELS]:
        lines = [(points(c, model), codec_style[c]) for c in codecs if points(c, model)]
        if lines:
            figures[f"time_{model}"] = line_chart(
                f"Storage time, {MODEL_STYLE[model][2]} – {name}", lines, "Level", runs
            )
    # 4. Time: Markov against MESA, per codec
    for codec in codecs:
        lines = [(points(codec, m), MODEL_STYLE[m]) for m in models
                 if m in TIME_MODELS and points(codec, m)]  # fmt: skip
        if len(lines) == 2:
            figures[f"time_markov_vs_mesa_{codec}"] = line_chart(
                f"{codec}: Markov vs MESA – {name}", lines, "Level", runs
            )
    return figures


def write_figures(test, figures):
    folder = os.path.join(test.path, "figures")
    shutil.rmtree(folder, ignore_errors=True)
    for kind in ("html", "pdf", "png"):
        os.makedirs(os.path.join(folder, kind))
    images = True
    for name, figure in figures.items():
        figure.write_html(
            os.path.join(folder, "html", name + ".html"), include_plotlyjs="cdn"
        )
        for kind in ("pdf", "png"):
            if not images:
                continue
            try:
                figure.write_image(os.path.join(folder, kind, f"{name}.{kind}"), scale=2)
            except Exception as error:
                images = False
                test.log(f"PDF and PNG graphs could not be written: {error}")
    return len(figures)


# -------------------------------------------------------------------- main --
def take_lock():
    """Only one test at a time: DNA_Aeon's working files would get mixed up."""
    os.makedirs(PATH_WORK, exist_ok=True)
    path = os.path.join(PATH_WORK, "lock")
    if os.path.exists(path):
        with open(path) as file:
            pid = file.read().strip()
        try:
            with open(f"/proc/{pid}/cmdline", "rb") as file:
                if b"run_overnight" in file.read():
                    sys.exit("Another test is still running. Stop it first with: start.ps1 -Stop")
        except OSError:
            pass  # that test is gone
    with open(path, "w") as file:
        file.write(str(os.getpid()))
    return path


def main():
    args = parse_args()
    if not args.resume and not args.file:
        sys.exit("Choose a file with --file or an earlier test with --resume")
    if args.plot_only and not args.resume:
        sys.exit("--plot-only needs --resume")
    unknown = set(args.models) - set(MODEL_STYLE)
    if unknown:
        sys.exit("Unknown error model: " + ", ".join(unknown))
    if args.file and not os.path.isfile(os.path.join(PATH_TEST_DATA, args.file)):
        sys.exit(f"File not found in Custom_Data: {args.file}")
    args.multipliers = sorted({float(x) for x in args.multipliers} - {0.0})
    args.years = sorted({float(x) for x in args.years} - {0.0})

    if args.resume and not args.plot_only:
        with open(os.path.join(PATH_RESULTS, args.resume, "settings.json"), encoding="utf-8") as file:
            if not json.load(file).get("rounds"):
                sys.exit("This test is from before 27 December 2026. It can only be redrawn"
                         " (--plot-only), not continued.")  # fmt: skip
    path_lock = None if args.plot_only else take_lock()
    test = Test(args)
    if not args.plot_only:
        path_stop = os.path.join(test.path, "STOP")
        if os.path.exists(path_stop):
            os.remove(path_stop)
        try:
            set_aeon_threads(0)  # in case an earlier test was cut off
            set_aeon_threads(test.settings.get("aeon_threads") or 0)
            test.prepare()
            test.run()
        except KeyboardInterrupt:
            test.stop_reason = "stopped by the user"
        except Exception:
            test.stop_reason = "stopped by an error in this script"
            test.log(traceback.format_exc())
        finally:
            set_aeon_threads(0)
            shutil.rmtree(PATH_WORK, ignore_errors=True)
            if path_lock and os.path.exists(path_lock):
                os.remove(path_lock)
        test.log("Runs: " + getattr(test, "stop_reason", "finished"))

    test.use_complete_rounds()
    if test.settings.get("show_all_runs"):
        test.log("The graphs show all runs, also of incomplete rounds")
    elif test.rounds_shown is not None:
        test.log(f"Complete rounds in the graphs: {test.rounds_shown}")
    summary = summarize(test, args.strict)
    if not summary:
        test.log("No results to show yet")
        return
    failures = write_tables(test, summary)
    test.log("First failures:")
    for line in failures:
        test.log(
            f"  {line['Codec']:<15} {line['Model']:<9}"
            f" {line['First_level_with_a_failure']} {line['Unit']}"
            f"  {line['Statuses_there']}  {line['First_message'][:100]}"
        )
    number = write_figures(test, build_figures(test, summary))
    test.log(f"{number} graphs and the tables are in {os.path.basename(test.path)}")
    if not args.plot_only:
        with open(os.path.join(test.path, "DONE"), "w") as file:
            file.write(test.stop_reason + "\n")


if __name__ == "__main__":
    main()
