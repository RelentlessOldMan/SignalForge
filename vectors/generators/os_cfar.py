"""Writes vectors/cases/os_cfar.json, stdlib only.

Ordered-statistic CFAR (conventions: Ordered-statistic CFAR; ADR 0699). For each cell, the
training cells of cell-averaging CFAR, N of them, and k = ceil(rank N / (2 train)). The
multiplier alpha solves prod_{i<k} (N - i)/(N - i + alpha) = pfa: here by bisection on that
product in exact rationals (not the log sum the implementations use), to 2^-80 relative. The
threshold is alpha times the k-th smallest training cell, and a cell is detected when its power
is above it, compared exactly. The hand cases have alpha = 2, 5 and 1 and are checked.

Run from the repo root: python vectors/generators/os_cfar.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import math
import pathlib
import sys
from fractions import Fraction as Fr

TOL = {"abs": 0.0, "rel": 1e-13}
cases = []


def pfa_at(big_n, k, a):
    p = Fr(1)
    for i in range(k):
        p *= Fr(big_n - i) / (big_n - i + a)
    return p


def multiplier(big_n, k, pfa):
    target = Fr(pfa)
    lo, hi = Fr(0), Fr(1)
    while pfa_at(big_n, k, hi) >= target:
        lo, hi = hi, 2 * hi
    while hi - lo > hi / 2**80:
        mid = (lo + hi) / 2
        if pfa_at(big_n, k, mid) < target:
            hi = mid
        else:
            lo = mid
    return hi


def cfar(x, guard, train, rank, pfa):
    q = [Fr(v) for v in x]
    thresholds, detections, alphas = [], [], {}
    for n in range(len(q)):
        cells = (
            q[max(n - guard - train, 0) : max(n - guard, 0)]
            + q[n + guard + 1 : n + guard + train + 1]
        )
        big_n = len(cells)
        k = -(-rank * big_n // (2 * train))
        if big_n not in alphas:
            alphas[big_n] = multiplier(big_n, k, pfa)
        t = alphas[big_n] * sorted(cells)[k - 1]
        # past 2^1000 kept exact, to be scaled before it is rounded (ADR 0707)
        thresholds.append(float(t) if t < 2**1000 else t)
        if q[n] > t:
            detections.append(n)
    return thresholds, detections


def scaled(v, shift):
    return math.ldexp(v, shift) if isinstance(v, float) else float(v * Fr(2) ** shift)


def add(cid, x, guard, train, rank, pfa, why, shift=0):
    thresholds, detections = cfar(x, guard, train, rank, pfa)
    cases.append(
        {
            "id": f"os_cfar.{cid}",
            "op": "os_cfar",
            "args": {
                "power": [math.ldexp(v, shift) for v in x],
                "guard": guard,
                "train": train,
                "rank": rank,
                "pfa": pfa,
            },
            "expected": {
                "thresholds": [scaled(v, shift) for v in thresholds],
                "detections": detections,
            },
            "tol": TOL,
            "source": why,
        }
    )
    return thresholds, detections


assert abs(multiplier(2, 2, 1 / 6) - 2) < 1e-15 and abs(multiplier(1, 1, 1 / 6) - 5) < 1e-15
t, d = add(
    "largest_of_two",
    [1.0, 1.0, 1.0, 5.0, 1.0, 1.0, 1.0],
    0,
    1,
    2,
    1 / 6,
    "N = 2, k = 2: 2/((2 + a)(1 + a)) = 1/6 at a = 2; at the ends N = 1, k = 1: a = 5",
)
assert d == [3] and [round(v, 12) for v in t] == [5, 2, 10, 2, 10, 2, 5], (t, d)
t, d = add(
    "smallest_of_two",
    [1.0, 3.0, 1.0, 5.0, 1.0],
    0,
    1,
    1,
    0.5,
    "N = 2, k = 1: 2/(2 + a) = 1/2 at a = 2; at the ends N = 1: a = 1",
)
assert d == [1, 3] and [round(v, 12) for v in t] == [3, 2, 6, 2, 5], (t, d)
add(
    "ones",
    [1.0] * 9,
    0,
    2,
    3,
    0.05,
    "every training cell 1, so each threshold is its multiplier; k = 2, 3, 3 for N = 2, 3, 4",
)
add(
    "mixed",
    [0.25, 1.5, 3.0, 0.75, 0.5, 0.125, 6.0, 2.25, 0.375, 2.5, 1.25, 0.75, 0.0, 1.5],
    1,
    3,
    4,
    0.01,
    "fourteen dyadic powers, guard 1, train 3, rank 4, pfa 0.01",
)
add("zeros", [0.0] * 5, 0, 2, 2, 0.5, "all zero: every threshold 0 and nothing above it")
add(
    "huge",
    [3.0, 2.0, 3.0, 2.0, 12.0, 2.0, 3.0, 2.0, 3.0],
    0,
    2,
    3,
    0.1,
    "dyadic powers times 2^1020 (ADR 0699)",
    shift=1020,
)
add(
    "tiny",
    [3.0, 2.0, 3.0, 2.0, 12.0, 2.0, 3.0, 2.0, 3.0],
    0,
    2,
    3,
    0.1,
    "the same powers times 2^-1000 (ADR 0699)",
    shift=-1000,
)
t, d = add(
    "subnormal",
    [7.0, 7.0, 4.0, 7.0, 7.0],
    0,
    1,
    2,
    0.5,
    "multiples of 2^-1074: cell 2's threshold is (sqrt 17 - 3)/2 7 = 3.93, below its 4; "
    "unscaled it would round to 4 (ADR 0699)",
    shift=-1074,
)
assert d == [1, 2, 3], d
t, d = add(
    "huge_multiplier",
    [1.875] * 3,
    0,
    1,
    2,
    1e-308,
    "1.875 x 2^-1000; N = 1, k = 1 at the ends: a = 1/pfa - 1 = 1e308, past 2^1023; N = 2, "
    "k = 2 in the middle: (1 + a)(2 + a) = 2/pfa (ADR 0707)",
    shift=-1000,
)
assert abs(t[0] / (1 / Fr(1e-308) - 1) / Fr(15, 8) - 1) < 1e-15, t

SUB3 = math.ldexp(3.0, -1074)
t, d = add("subnormal_sum", [0.0, SUB3, 0.0, 0.0, 1.0], 0, 1, 1, 1e-30,
    "cell 0's one training cell is 3 x 2^-1074: its threshold is (1/pfa - 1) 3 x 2^-1074, "
    "about 1.5e-293, a normal double; the sum is subnormal (ADR 0708)")
assert abs(t[0] / ((1 / 1e-30 - 1) * SUB3) - 1) < 1e-14, t[0]

# ADR 0965: the k-th cell unscaled, and the cell compared exactly
add("far_below_the_largest", [1e-300, 3e-300, 1e-300, 0.0, 0.0, 0.0, 2.0**202], 0, 1, 1, 0.5,
    "the 2^202 sets no other cell's threshold: cell 1's is 2 (1/0.5 - 1) 1e-300 / 1, the "
    "smaller of its two training cells times alpha = 2; scaled by the record's largest it "
    "flushed to 0 (ADR 0965)")
U = math.ldexp(1.0, -1074)
add("subnormal_against_its_threshold", [4 * U, 5 * U, 4 * U, 0.0, 0.0, 0.0, 0.0, 1.0], 0, 1, 1,
    0.625, "rank 1 of 2: alpha = 2 (1/0.625 - 1) = 1.2, so cell 1's threshold is 4.8 x 2^-1074, "
    "below its 5 x 2^-1074, though it rounds to 5 x 2^-1074 as a double (ADR 0965)")


def err(cid, why, **args):
    base = {"power": [1.0] * 5, "guard": 0, "train": 2, "rank": 2, "pfa": 0.1}
    base.update(args)
    cases.append(
        {
            "id": f"os_cfar.{cid}",
            "op": "os_cfar",
            "args": base,
            "error": "invalid_argument",
            "source": why,
        }
    )


err("rank_zero", "rank must be at least 1", rank=0)
err("rank_too_big", "rank must be at most 2 train", rank=5)
err("train_zero", "train must be at least 1", train=0, rank=1)
err("pfa_one", "pfa must be in (0, 1)", pfa=1.0)
err("too_short", "2 (guard + train) + 1 = 7 cells needed", guard=1)
err("negative", "power must be non-negative", power=[1.0, -1.0, 1.0, 1.0, 1.0])
err(
    "pfa_tiny",
    "N = 1, k = 1 at the ends: a = 1/pfa - 1 passes the doubles",
    power=[1.0] * 3,
    train=1,
    rank=1,
    pfa=1e-320,
)
err("train_huge", "2 (guard + train) + 1 cells needed, far more than 5; 2 train passes a 32-bit "
    "int", train=2**30, rank=1)

doc = {
    "schema": 1,
    "suite": "os_cfar",
    "description": "Ordered-statistic CFAR (conventions: Ordered-statistic CFAR; ADR 0699).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "os_cfar.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/os_cfar.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
