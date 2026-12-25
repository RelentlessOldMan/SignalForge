"""Writes vectors/cases/os_cfar_2d.json, stdlib only.

Two-dimensional ordered-statistic CFAR (conventions: Two-dimensional ordered-statistic CFAR;
ADR 0705). For cell (r, c), the training cells are those of the map with |i - r| <= guard_r +
train_r and |j - c| <= guard_c + train_c, but not both |i - r| <= guard_r and |j - c| <= guard_c,
found here cell by cell from that rule, N of them, of N_full in a full window; k = ceil(rank N /
N_full). The multiplier alpha solves prod_{i<k} (N - i)/(N - i + alpha) = pfa: here by bisection
on that product in exact rationals (not the log sum the implementations use), to 2^-80 relative.
The threshold is alpha times the k-th smallest training cell, and a cell is detected when its
power is above it, compared exactly. The hand cases have alpha = 8, 5, 3, 2 and 1 and are checked.

Run from the repo root: python vectors/generators/os_cfar_2d.py [--check]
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
    q = [[Fr(v) for v in row] for row in x]
    rows, cols = len(q), len(q[0])
    pr, pc = guard[0] + train[0], guard[1] + train[1]
    full = (2 * pr + 1) * (2 * pc + 1) - (2 * guard[0] + 1) * (2 * guard[1] + 1)
    thresholds, detections, alphas = [], [], {}
    for r in range(rows):
        out = []
        for c in range(cols):
            cells = [q[i][j] for i in range(rows) for j in range(cols)
                     if abs(i - r) <= pr and abs(j - c) <= pc
                     and not (abs(i - r) <= guard[0] and abs(j - c) <= guard[1])]
            big_n = len(cells)
            k = -(-rank * big_n // full)
            if (big_n, k) not in alphas:
                alphas[big_n, k] = multiplier(big_n, k, pfa)
            t = alphas[big_n, k] * sorted(cells)[k - 1]
            out.append(float(t))
            if q[r][c] > t:
                detections.append([r, c])
        thresholds.append(out)
    return thresholds, detections


def add(cid, x, guard, train, rank, pfa, why, shift=0):
    thresholds, detections = cfar(x, guard, train, rank, pfa)
    expected = {"thresholds": [[math.ldexp(v, shift) for v in row] for row in thresholds],
                "detections": detections}
    cases.append({"id": f"os_cfar_2d.{cid}", "op": "os_cfar_2d",
                  "args": {"power": [[math.ldexp(v, shift) for v in row] for row in x],
                           "guard": list(guard), "train": list(train), "rank": rank, "pfa": pfa},
                  "expected": expected, "tol": TOL, "source": why})
    return thresholds, detections


def grid(rows, cols, v=1.0):
    return [[v] * cols for _ in range(rows)]


x = grid(5, 5, 2.0)
x[1][1] = 1.0
x[2][2] = 17.0
t, d = add("smallest", x, (0, 0), (1, 1), 1, 0.5,
           "rank 1 of 8, pfa 1/2: N / (N + a) = 1/2, so a = N with k = 1 everywhere; 8 x 1 at "
           "the middle, 8 x 2 = 16 next to it, 5 x 2 at an edge, 3 x 2 at a corner, 3 x 1 at the "
           "corner by the 1; the 17 is above 8")
assert [t[2][2], t[2][3], t[0][3], t[0][4], t[0][0]] == [8, 16, 10, 6, 3] and d == [[2, 2]], t

x = grid(5, 5)
x[0][2] = 3.0
t, d = add("largest", x, (0, 0), (1, 1), 6, 0.25,
           "rank 6 of 8, pfa 1/4; an edge cell has N = 5 and k = ceil(30/8) = 4, a corner N = 3 "
           "and k = ceil(18/8) = 3, 3! / ((3 + a)(2 + a)(1 + a)) = 1/4 at a = 1, its largest 1")
assert t[0][0] == 1 and t[4][4] == 1, (t[0][0], t[4][4])

DYADIC = [0.25, 1.5, 3.0, 0.75, 0.5, 0.125, 6.0, 2.25, 0.375, 2.5, 1.25, 0.75, 0.0, 1.5]


def dyadic(rows, cols, k):
    return [[DYADIC[(k + 5 * i + 3 * j) % len(DYADIC)] for j in range(cols)] for i in range(rows)]


x = dyadic(6, 7, 0)
x[2][3] = 40.0
add("uneven_window", x, (1, 0), (1, 2), 12, 0.01,
    "dyadic powers, guard 1 row and 0 columns, train 1 row and 2 columns, N_full = 22, rank 12; "
    "a 40 at (2, 3)")
x = dyadic(9, 5, 3)
x[4][2] = 30.0
add("rows_only", x, (0, 2), (2, 0), 7, 0.05,
    "train 2 rows and 0 columns, guard 0 rows and 2 columns: only the rows above and below the "
    "cell train, N_full = 20, rank 7")
add("columns_only", dyadic(3, 8, 6), (1, 1), (0, 1), 2, 0.1,
    "train 0 rows and 1 column, guard 1 each way: the three guard rows train left and right, "
    "N_full = 6, rank 2")
add("one_row", [[1.0, 1.0, 1.0, 5.0, 1.0, 1.0, 1.0]], (0, 0), (0, 1), 2, 1 / 6,
    "one row, guard (0, 0), train (0, 1), rank 2: os_cfar's largest-of-two case, a = 2 inside "
    "and 5 at the ends; thresholds 5, 2, 10, 2, 10, 2, 5")
assert cases[-1]["expected"]["thresholds"] == [[5, 2, 10, 2, 10, 2, 5]]
add("zeros", grid(3, 3, 0.0), (0, 0), (1, 1), 4, 0.5, "all zero: every threshold 0, nothing above")
x = grid(5, 5, 4.0)
x[2][2] = 5.0
pfa = 8 / 9.2
t, d = add("subnormal", x, (0, 0), (1, 1), 1, pfa,
           "integer multiples of 2^-1074, rank 1: alpha = 8 (1/pfa - 1), about 1.2, so the "
           "middle cell's threshold is 4.8 x 2^-1074, below its 5 x 2^-1074, and is reported "
           "rounded to 5 x 2^-1074; unscaled, it would round to 5 before the comparison and the "
           "cell would be lost (ADR 0705)", shift=-1074)
assert [2, 2] in d and abs(t[2][2] - 4.8) < 1e-12, (d, t[2][2])
assert math.ldexp(t[2][2], -1074) == math.ldexp(5.0, -1074)

SUB3 = math.ldexp(3.0, -1074)
t, d = add("subnormal_sum", [[0.0, SUB3, 0.0, 0.0, 1.0]], (0, 0), (0, 1), 1, 1e-30,
    "cell 0's one training cell is 3 x 2^-1074: its threshold is (1/pfa - 1) 3 x 2^-1074, "
    "about 1.5e-293, a normal double; the sum is subnormal (ADR 0708)")
assert abs(t[0][0] / ((1 / 1e-30 - 1) * SUB3) - 1) < 1e-14, t[0][0]

# ADR 0965: the k-th cell unscaled
x = [[1e-300] * 5 for _ in range(4)]
x[1][2] = 4e-300
x[3][4] = 2.0**202
add("far_below_the_largest", x, (0, 0), (1, 1), 4, 0.5,
    "1e-300s with a 4e-300 at (1, 2) and 2^202 at (3, 4): scaled by the map's largest the "
    "k-th cells flushed to 0 (ADR 0965)")


def err(cid, why, **args):
    base = {"power": grid(3, 3), "guard": [0, 0], "train": [1, 1], "rank": 1, "pfa": 0.1}
    base.update(args)
    cases.append({"id": f"os_cfar_2d.{cid}", "op": "os_cfar_2d", "args": base,
                  "error": "invalid_argument", "source": why})


err("guard_negative", "guard must be non-negative", guard=[-1, 0])
err("train_zero", "train must not be (0, 0)", train=[0, 0])
err("rank_zero", "rank must be at least 1", rank=0)
err("rank_past_full", "rank must be at most N_full = 8", rank=9)
err("pfa_one", "pfa must be in (0, 1)", pfa=1.0)
err("too_few_rows", "2 (guard_r + train_r) + 1 = 3 rows needed", power=grid(2, 3))
err("negative", "power must be non-negative", power=[[1.0, 1.0, 1.0], [1.0, -1.0, 1.0],
                                                     [1.0, 1.0, 1.0]])
err("pfa_tiny", "one training cell at the corners: alpha = 1/pfa - 1 passes the doubles",
    train=[0, 1], rank=2, pfa=1e-320)
err("guard_rows_huge", "2 (guard_r + train_r) + 1 rows needed, far more than 3; 2 (guard_r + "
    "train_r) passes a 32-bit int", guard=[2**30 - 1, 0])

doc = {
    "schema": 1,
    "suite": "os_cfar_2d",
    "description": "Two-dimensional ordered-statistic CFAR (conventions: Two-dimensional "
                   "ordered-statistic CFAR; ADR 0705).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "os_cfar_2d.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/os_cfar_2d.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
