"""Writes vectors/cases/ca_cfar.json, stdlib only.

Cell-averaging CFAR (conventions: Cell-averaging CFAR; ADR 0697): for each cell, the training
cells up to `train` on each side beyond `guard` guard cells, those inside the record; with N of
them summing to S (exact, in rationals, from dyadic powers), the threshold is
expm1(-ln(pfa) / N) * S, S and the product rounded to 53 significant bits (not the subnormal
grid, ADR 0965), and the cell is detected when its power is above that. The
hand cases take pfa = 1/16, where 16^(1/N) - 1 is 1 at N = 4 and 3 at N = 2, and are checked
against hand values.

Run from the repo root: python vectors/generators/ca_cfar.py [--check]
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
    q = [Fr(v) for v in x]
    thresholds, detections = [], []
    for n in range(len(q)):
        cells = q[max(n - guard - train, 0):max(n - guard, 0)] + q[n + guard + 1:n + guard + train + 1]
        # the sum and k S at 53 bits, and the cell compared with that exactly (ADR 0965)
        t = round53(Fr(math.expm1(-math.log(pfa) / len(cells))) * round53(sum(cells, Fr(0))))
        thresholds.append(float(t))
        if q[n] > t:
            detections.append(n)
    return thresholds, detections


def add(cid, x, guard, train, pfa, why, shift=0):
    thresholds, detections = cfar(x, guard, train, pfa)
    expected = {"thresholds": [math.ldexp(v, shift) for v in thresholds], "detections": detections}
    cases.append({"id": f"ca_cfar.{cid}", "op": "ca_cfar",
                  "args": {"power": [math.ldexp(v, shift) for v in x], "guard": guard,
                           "train": train, "pfa": pfa},
                  "expected": expected, "tol": TOL, "source": why})
    return thresholds, detections


t, d = add("one_target", [1.0, 1.0, 1.0, 1.0, 9.0, 1.0, 1.0, 1.0, 1.0], 0, 2, 1 / 16,
           "pfa = 1/16: at N = 4 the threshold is the training sum, at N = 3 (cells 1 and 7) "
           "(16^(1/3) - 1) S, at N = 2 (the ends) 3 S; the 9 is above its 4")
assert abs(t[4] - 4) < 1e-15 and abs(t[2] - 12) < 1e-14 and abs(t[0] - 6) < 1e-14, t
assert d == [4], d
t, d = add("guard_cells", [1.0, 1.0, 1.0, 8.0, 8.0, 1.0, 1.0, 1.0], 1, 2, 1 / 16,
           "a two-cell target: with a guard cell each 8 trains on four 1s, so 8 > 4")
assert abs(t[3] - 4) < 1e-15 and abs(t[4] - 4) < 1e-15 and d == [3, 4], (t, d)
t, d = add("shortest", [1.0, 2.0, 0.5, 1.0, 1.0], 0, 2, 1 / 16,
           "the shortest record for train 2: pfa = 1/16, so 3 S at the ends (N = 2), "
           "S at the middle (N = 4)")
assert abs(t[0] - 7.5) < 1e-14 and abs(t[2] - 5) < 1e-14 and d == [], (t, d)
add("mixed", [0.25, 1.5, 3.0, 0.75, 0.5, 0.125, 6.0, 2.25, 0.375, 2.5, 1.25, 0.75, 0.0, 1.5],
    1, 3, 0.01, "fourteen dyadic powers, guard 1, train 3, pfa 0.01")
add("zeros", [0.0] * 5, 0, 2, 0.5, "all zero: every threshold 0 and nothing above it")
t, d = add("huge", [3.0, 2.0, 3.0, 2.0, 12.0, 2.0, 3.0, 2.0, 3.0], 0, 2, 0.5,
           "dyadic powers times 2^1020: the training sums are past the doubles, the thresholds "
           "are not; the unscaled thresholds times 2^1020 (ADR 0697)", shift=1020)
# by hand: 3 > (sqrt 2 - 1) 5 at the ends and 12 > (2^(1/4) - 1) 10 at the middle
assert d == [0, 4, 8], d
add("tiny", [3.0, 2.0, 3.0, 2.0, 12.0, 2.0, 3.0, 2.0, 3.0], 0, 2, 0.5,
    "the same powers times 2^-1000 (ADR 0697)", shift=-1000)

t, d = add("subnormal", [5.0, 5.0, 5.0, 5.0, 4.0, 5.0, 6.0, 5.0, 5.0], 0, 2, 0.5,
           "integer multiples of 2^-1074: each cell is above its threshold, (2^(1/4) - 1) 21 = 3.97 "
           "at cell 4; unscaled, that threshold would round to 4 (ADR 0697)", shift=-1074)
assert d == list(range(9)), d
pfa = 1e-306
add("pfa_near_top", [1.0, 1.0, 1.0], 0, 1, pfa,
    "one cell at the ends: 1/pfa - 1 = 1e306, two in the middle: 2 (1/sqrt(pfa) - 1); "
    "expm1 near 704, where (exp(x) - 1) x passes the doubles")
cases[-1]["expected"]["thresholds"] = [1 / pfa - 1, 2 * (1 / math.sqrt(pfa) - 1), 1 / pfa - 1]
cases[-1]["tol"] = {"abs": 0.0, "rel": 1e-12}  # exp(704) magnifies an ulp of ln(pfa) 704 times

pfa = 1e-308
v = math.ldexp(1.9, -1000)
ends = float(Fr(math.expm1(-math.log(pfa))) * Fr(v))
middle = float(Fr(math.expm1(-math.log(pfa) / 2)) * 2 * Fr(v))
assert 1.7e7 < ends < 1.8e7 and math.expm1(-math.log(pfa)) * 1.9 == math.inf
cases.append({"id": "ca_cfar.huge_threshold_of_tiny_power", "op": "ca_cfar",
              "args": {"power": [v] * 3, "guard": 0, "train": 1, "pfa": pfa},
              "expected": {"thresholds": [ends, middle, ends], "detections": []},
              "tol": {"abs": 0.0, "rel": 1e-13},
              "source": "1.9 x 2^-1000 everywhere, one training cell at the ends: expm1(-ln pfa) "
                        "1.9 x 2^-1000, about 1.8e7, in rationals, though at the scale the power is "
                        "taken the product passes 2^1024 (ADR 0706)"})

SUB3 = math.ldexp(3.0, -1074)
t, d = add("subnormal_sum", [0.0, SUB3, 0.0, 0.0, 1.0], 0, 1, 1e-30,
    "cell 0's one training cell is 3 x 2^-1074: its threshold is (1/pfa - 1) 3 x 2^-1074, "
    "about 1.5e-293, a normal double; the sum is subnormal (ADR 0708)")
assert abs(t[0] / ((1 / 1e-30 - 1) * SUB3) - 1) < 1e-14, t[0]

# ADR 0965: each cell's training cells at their own scale, and the cell compared exactly
t, d = add("far_below_the_largest", [1e-300, 3e-300, 1e-300, 0.0, 0.0, 0.0, 2.0**202], 0, 1, 0.5,
           "the 2^202 sets no other window's scale: cell 1's threshold is (sqrt 2 - 1) 2e-300, "
           "below its 3e-300; scaled by the record's largest it flushed to 0 (ADR 0965)")
assert d == [1, 6] and abs(t[1] / ((math.sqrt(2) - 1) * 2e-300) - 1) < 1e-14, (t, d)
U = math.ldexp(1.0, -1074)
t, d = add("subnormal_against_its_threshold", [4 * U, 5 * U, 4 * U, 0.0, 0.0, 0.0, 0.0, 1.0], 0, 1,
           1 / 2.56, "cell 1's threshold is (1.6 - 1) 8 x 2^-1074 = 4.8 x 2^-1074, below its "
           "5 x 2^-1074, though it rounds to 5 x 2^-1074 as a double (ADR 0965)")
assert 1 in d and t[1] == 5 * U, (t, d)

t, d = add("huge_right_side", [1.0] * 3 + [1.5e308] * 4, 0, 2, 0.5,
           "cell 2's left side is 1s and its right 1.5e308s: the window takes the scale of its "
           "largest cell, wherever it is, so 0.189 x 3e308 is finite (ADR 0965)")
assert all(math.isfinite(v) for v in t) and d == [0, 3, 4, 5, 6], (t, d)


def err(cid, why, **args):
    base = {"power": [1.0] * 5, "guard": 0, "train": 2, "pfa": 0.1}
    base.update(args)
    cases.append({"id": f"ca_cfar.{cid}", "op": "ca_cfar", "args": base,
                  "error": "invalid_argument", "source": why})


err("guard_negative", "guard must be non-negative", guard=-1)
err("train_zero", "train must be at least 1", train=0)
err("pfa_zero", "pfa must be in (0, 1)", pfa=0.0)
err("pfa_one", "pfa must be in (0, 1)", pfa=1.0)
err("too_short", "2 (guard + train) + 1 = 7 cells needed", guard=1)
err("negative", "power must be non-negative", power=[1.0, -1.0, 1.0, 1.0, 1.0])
err("inf", "power must be finite", power=[1.0, "inf", 1.0, 1.0, 1.0])
err("pfa_tiny", "one training cell at the ends: 1/pfa - 1 passes the doubles",
    power=[1.0] * 3, train=1, pfa=1e-320)
err("train_int_max", "2 (guard + train) + 1 cells needed, far more than 5; 2 train passes a "
    "32-bit int", train=2**31 - 1)
err("guard_int_max", "2 (guard + train) + 1 cells needed, far more than 5; guard + train "
    "passes a 32-bit int", guard=2**31 - 1)

doc = {
    "schema": 1,
    "suite": "ca_cfar",
    "description": "Cell-averaging CFAR (conventions: Cell-averaging CFAR; ADR 0697).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "ca_cfar.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/ca_cfar.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
