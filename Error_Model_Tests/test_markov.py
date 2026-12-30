"""
Checks for Source/simulate_errors_markov.py. Run it again after you change the
module by hand:
    python Error_Model_Tests/test_markov.py
"""

import os
import random
import sys

import numpy as np

sys.path.insert(
    0,
    os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "Source"),
)
import simulate_errors_markov as sim

random.seed(1)
np.random.seed(1)
BASES = "ACGT"
MONTHS = 10000 * 12


def random_sequences(count, length):
    return ["".join(random.choices(BASES, k=length)) for _ in range(count)]


def check(name, ok, info=""):
    print(("ok      " if ok else "FAILED  ") + name + (f"  ({info})" if info else ""))
    check.failed |= not ok


check.failed = False

# The 2x2 example from the drawing: P^2 * x = (0.84, 0.16)
example = sim.np_matrix_after(np.array([[0.9, 0.3], [0.1, 0.7]]), 2) @ [1, 0]
check("2x2 example gives 0.84 / 0.16", np.allclose(example, [0.84, 0.16]), str(example))

P = sim.np_build_monthly_matrix()
check("columns of P sum to 1", np.allclose(P.sum(axis=0), 1, atol=1e-15))
for t in (1, 12, MONTHS, 10**9):
    Pt = sim.np_matrix_after(P, t)
    check(f"columns of P^{t} sum to 1", np.allclose(Pt.sum(axis=0), 1, atol=1e-12) and (Pt >= 0).all())
check("P^t tends to 25 % per base", np.allclose(sim.np_matrix_after(P, 10**9), 0.25))

# P^t against the known closed formula of the Kimura model (continuous time)
m = sim._FLOAT_SUBSTITUTION_RATE_PER_MONTH
ts, tv = m / 2, m / 4
exact_ts = 0.25 + 0.25 * np.exp(-4 * tv * MONTHS) - 0.5 * np.exp(-2 * (ts + tv) * MONTHS)
Pt = sim.np_matrix_after(P, MONTHS)
check("P^t matches the Kimura formula", abs(Pt[2, 0] - exact_ts) < 1e-7, f"{Pt[2, 0]:.6f} / {exact_ts:.6f}")

seqs = random_sequences(5000, 200)  # 1 million bases
same, res = sim.tuple_simulate_errors(seqs, 0)
check("0 months changes nothing", same == seqs and res["Total_number_of_errors"] == 0)

# Substitutions only, so old and new bases can be compared one by one
counts = np.zeros((4, 4))
for s in seqs:
    new, _ = sim.string_simulate_substitution(s, Pt)
    old_i = np.array([BASES.index(c) for c in s])
    new_i = np.array([BASES.index(c) for c in new])
    np.add.at(counts, (new_i, old_i), 1)
share = counts / counts.sum(axis=0)
check("simulated matrix matches P^t", np.abs(share - Pt).max() < 0.002, f"largest difference {np.abs(share - Pt).max():.5f}")
transitions = counts[2, 0] + counts[0, 2] + counts[3, 1] + counts[1, 3]
changed = counts.sum() - np.trace(counts)
ratio = transitions / ((changed - transitions) / 2)
# A little under 2, because repeated hits blur the bias over time
expected = Pt[2, 0] / Pt[1, 0]
check("transition : each transversion as in P^t", abs(ratio - expected) < 0.06, f"{ratio:.3f}, expected {expected:.3f}; P itself {P[2, 0] / P[1, 0]:.3f}")

# Cut every sequence in two, apply P^t to both halves, join them again
split_changed = sum(
    sim.string_simulate_substitution(part, Pt)[1]
    for s in seqs for part in (s[:77], s[77:])
)
check("splitting makes no difference", abs(split_changed - changed) < 4 * np.sqrt(2 * changed), f"{split_changed} / {int(changed)} substitutions")

mod, res = sim.tuple_simulate_errors(seqs, MONTHS)
total = res["Total_number_of_nucleotides"]
prob = sim.dict_initialize_probabilities(MONTHS)
for key in ("Substitutions", "Deletions", "Insertions"):
    got = res["Number_of_" + key.lower()] / total
    check(f"{key.lower()} match the formula", abs(got - prob[key]) < 0.001, f"{got:.5f} / {prob[key]:.5f}")
check("length change = insertions - deletions",
      sum(map(len, mod)) - total == res["Number_of_insertions"] - res["Number_of_deletions"])
check("number of sequences unchanged", len(mod) == len(seqs))

for years in (100, 1000, 10000, 25000):
    p = sim.dict_initialize_probabilities(years * 12)
    print(f"        {years:>6} years: {sum(p.values()):.5f} errors per base")

print("\nSome checks FAILED" if check.failed else "\nAll checks passed")
sys.exit(check.failed)
