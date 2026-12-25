"""Writes vectors/cases/ca_cfar_2d.json, stdlib only.

Two-dimensional cell-averaging CFAR (conventions: Two-dimensional cell-averaging CFAR; ADR 0704):
for cell (r, c), the training cells are those of the map with |i - r| <= guard_r + train_r and
|j - c| <= guard_c + train_c, but not both |i - r| <= guard_r and |j - c| <= guard_c, found here
cell by cell from that rule. With N of them summing to S (exact, in rationals, from dyadic
powers), the threshold is expm1(-ln(pfa) / N) * S, S and the product rounded to 53 significant
bits (not the subnormal grid, ADR 0965), and the cell is detected when its power is above that. The hand cases take pfa = 2^-8, where 256^(1/N) - 1 is 1 at N = 8.

Run from the repo root: python vectors/generators/ca_cfar_2d.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import math
import pathlib
import sys
from fractions import Fraction as Fr

TOL = {"abs": 0.0, "rel": 1e-14}
cases = []


def round53(v):
    """v rounded to 53 significant bits, not to the subnormal grid (ADR 0965)."""
    if v == 0:
        return v
    shift = 60 - (v.numerator.bit_length() - v.denominator.bit_length())
    return Fr(float(v * Fr(2) ** shift)) / Fr(2) ** shift


def cfar(x, guard, train, pfa):
    q = [[Fr(v) for v in row] for row in x]
    rows, cols = len(q), len(q[0])
    thresholds, detections = [], []
    for r in range(rows):
        out = []
        for c in range(cols):
            cells = [q[i][j] for i in range(rows) for j in range(cols)
                     if abs(i - r) <= guard[0] + train[0] and abs(j - c) <= guard[1] + train[1]
                     and not (abs(i - r) <= guard[0] and abs(j - c) <= guard[1])]
            # the sum and k S at 53 bits, and the cell compared with that exactly (ADR 0965)
            t = round53(Fr(math.expm1(-math.log(pfa) / len(cells))) * round53(sum(cells, Fr(0))))
            out.append(float(t))
            if q[r][c] > t:
                detections.append([r, c])
        thresholds.append(out)
    return thresholds, detections


def add(cid, x, guard, train, pfa, why, shift=0):
    thresholds, detections = cfar(x, guard, train, pfa)
    expected = {"thresholds": [[math.ldexp(v, shift) for v in row] for row in thresholds],
                "detections": detections}
    cases.append({"id": f"ca_cfar_2d.{cid}", "op": "ca_cfar_2d",
                  "args": {"power": [[math.ldexp(v, shift) for v in row] for row in x],
                           "guard": list(guard), "train": list(train), "pfa": pfa},
                  "expected": expected, "tol": TOL, "source": why})
    return thresholds, detections


def grid(rows, cols, v=1.0):
    return [[v] * cols for _ in range(rows)]


x = grid(5, 5)
x[2][2] = 9.0
t, d = add("one_target", x, (0, 0), (1, 1), 2.0**-8,
           "pfa = 2^-8: an inner cell has eight training cells and threshold their sum, 8 at the "
           "middle and 16 next to the 9; a corner has three, (2^(8/3) - 1) 3; the 9 is above 8")
assert abs(t[2][2] - 8) < 1e-14 and abs(t[1][1] - 16) < 1e-14 and d == [[2, 2]], (t, d)
assert abs(t[0][0] - (2 ** (8 / 3) - 1) * 3) < 1e-14

x = grid(7, 7)
for i in (3, 4):
    for j in (3, 4):
        x[i][j] = 8.0
t, d = add("guard_cells", x, (1, 1), (1, 1), 2.0**-8,
           "a 2 x 2 target of 8s: with a guard cell each way, each 8 trains on sixteen cells, the "
           "other three 8s inside its guard, so it is above its threshold")
assert d == [[3, 3], [3, 4], [4, 3], [4, 4]], d

DYADIC = [0.25, 1.5, 3.0, 0.75, 0.5, 0.125, 6.0, 2.25, 0.375, 2.5, 1.25, 0.75, 0.0, 1.5]


def dyadic(rows, cols, k):
    return [[DYADIC[(k + 5 * i + 3 * j) % len(DYADIC)] for j in range(cols)] for i in range(rows)]


x = dyadic(6, 7, 0)
x[2][3] = 40.0
add("uneven_window", x, (1, 0), (1, 2), 0.01,
    "dyadic powers, guard 1 row and 0 columns, train 1 row and 2 columns: the window is 5 x 5 "
    "with a 3 x 1 guard; a 40 at (2, 3)")
x = dyadic(9, 5, 3)
x[4][2] = 30.0
add("rows_only", x, (0, 2), (2, 0), 0.05,
    "train 2 rows and 0 columns, guard 0 rows and 2 columns: only the rows above and below the "
    "cell train, across 5 columns")
x = dyadic(3, 8, 6)
add("columns_only", x, (1, 1), (0, 1), 0.1,
    "train 0 rows and 1 column, guard 1 each way: the three guard rows train left and right, "
    "one column each")
add("one_row", [[1.0, 2.0, 0.5, 1.0, 1.0]], (0, 0), (0, 2), 1 / 16,
    "one row, guard (0, 0), train (0, 2): ca_cfar's ends case, 3 S at the ends (N = 2)")
add("zeros", grid(3, 3, 0.0), (0, 0), (1, 1), 0.5, "all zero: every threshold 0, nothing above")
x = grid(5, 5, 3.0)
for i in range(0, 5, 2):
    for j in range(1, 5, 2):
        x[i][j] = 2.0
x[2][2] = 4.0
t, d = add("huge", x, (0, 0), (1, 1), 0.5,
           "powers of 2, 3 and a 4 times 2^1021: eight training cells sum to at least 18 x 2^1021, "
           "past the doubles, the thresholds do not; the unscaled thresholds times 2^1021 "
           "(ADR 0704)", shift=1021)
assert min(sum(v for i, row in enumerate(x) for j, v in enumerate(row)
               if abs(i - r) <= 1 and abs(j - c) <= 1 and (i, j) != (r, c))
           for r in range(1, 4) for c in range(1, 4)) > 8  # 8 x 2^1021 = 2^1024
add("tiny", x, (0, 0), (1, 1), 0.5, "the same powers times 2^-1000 (ADR 0704)", shift=-1000)


pfa = 1e-308
v = math.ldexp(1.9, -1000)
ends = float(Fr(math.expm1(-math.log(pfa))) * Fr(v))
middle = float(Fr(math.expm1(-math.log(pfa) / 2)) * 2 * Fr(v))
assert 1.7e7 < ends < 1.8e7 and math.expm1(-math.log(pfa)) * 1.9 == math.inf
cases.append({"id": "ca_cfar_2d.huge_threshold_of_tiny_power", "op": "ca_cfar_2d",
              "args": {"power": [[v] * 3, [v] * 3], "guard": [0, 0], "train": [0, 1], "pfa": pfa},
              "expected": {"thresholds": [[ends, middle, ends]] * 2, "detections": []},
              "tol": {"abs": 0.0, "rel": 1e-13},
              "source": "1.9 x 2^-1000 everywhere, one training cell at the ends: expm1(-ln pfa) "
                        "1.9 x 2^-1000, about 1.8e7, in rationals, though at the scale the power is "
                        "taken the product passes 2^1024 (ADR 0706)"})

SUB3 = math.ldexp(3.0, -1074)
t, d = add("subnormal_sum", [[0.0, SUB3, 0.0, 0.0, 1.0]], (0, 0), (0, 1), 1e-30,
    "cell 0's one training cell is 3 x 2^-1074: its threshold is (1/pfa - 1) 3 x 2^-1074, "
    "about 1.5e-293, a normal double; the sum is subnormal (ADR 0708)")
assert abs(t[0][0] / ((1 / 1e-30 - 1) * SUB3) - 1) < 1e-14, t[0][0]

# ADR 0965: each cell's training cells at their own scale
x = [[1e-300] * 5 for _ in range(4)]
x[1][2] = 4e-300
x[3][4] = 2.0**202
t, d = add("far_below_the_largest", x, (0, 0), (1, 1), 0.5,
           "1e-300s with a 4e-300 at (1, 2) and 2^202 at (3, 4): the 2^202 sets no scale but its "
           "neighbours'; scaled by the map's largest the small sums flushed to 0 (ADR 0965)")
assert [1, 2] in [list(v) for v in d] and t[0][0] > 0, (t, d)


def err(cid, why, **args):
    base = {"power": grid(3, 3), "guard": [0, 0], "train": [1, 1], "pfa": 0.1}
    base.update(args)
    cases.append({"id": f"ca_cfar_2d.{cid}", "op": "ca_cfar_2d", "args": base,
                  "error": "invalid_argument", "source": why})


err("guard_negative", "guard must be non-negative", guard=[0, -1])
err("train_negative", "train must be non-negative", train=[-1, 1])
err("train_zero", "train must not be (0, 0)", train=[0, 0])
err("pfa_zero", "pfa must be in (0, 1)", pfa=0.0)
err("pfa_one", "pfa must be in (0, 1)", pfa=1.0)
err("too_few_rows", "2 (guard_r + train_r) + 1 = 3 rows needed", power=grid(2, 3))
err("too_few_columns", "2 (guard_c + train_c) + 1 = 5 columns needed", power=grid(5, 4),
    guard=[1, 1])
err("negative", "power must be non-negative", power=[[1.0, 1.0, 1.0], [1.0, -1.0, 1.0],
                                                     [1.0, 1.0, 1.0]])
err("inf", "power must be finite", power=[[1.0, 1.0, 1.0], [1.0, "inf", 1.0], [1.0, 1.0, 1.0]])
err("pfa_tiny", "one training cell at the corners: 1/pfa - 1 passes the doubles",
    train=[0, 1], pfa=1e-320)
err("guard_rows_huge", "2 (guard_r + train_r) + 1 rows needed, far more than 3; 2 (guard_r + "
    "train_r) passes a 32-bit int", guard=[2**30 - 1, 0])
err("guard_columns_huge", "2 (guard_c + train_c) + 1 columns needed, far more than 3; 2 (guard_c "
    "+ train_c) passes a 32-bit int", guard=[0, 2**30 - 1])

doc = {
    "schema": 1,
    "suite": "ca_cfar_2d",
    "description": "Two-dimensional cell-averaging CFAR (conventions: Two-dimensional "
                   "cell-averaging CFAR; ADR 0704).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "ca_cfar_2d.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/ca_cfar_2d.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
