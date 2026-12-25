"""Writes vectors/cases/go_so_cfar.json, stdlib only.

Greatest-of and smallest-of CFAR (conventions: Greatest-of and smallest-of CFAR; ADR 0700). For
each cell, the training cells of cell-averaging CFAR, p on one side and q on the other. With
both sides present the threshold is alpha times the greater (or smaller) side mean, where alpha
makes the false-alarm probability in exponential noise pfa. That probability is computed here
in exact rationals from its closed form, each side's whole probability (p/(p+alpha))^p less the
finite smallest-of terms C(p+j-1, j) p^p q^j / (p+q+alpha)^(p+j), j < q (not the series in logs
the implementations use), and alpha is bisected on it to 2^-80 relative. A cell with one side
uses cell-averaging CFAR's threshold, (pfa^(-1/q) - 1) times its sum, with the root bisected in
rationals too. Detections are compared exactly. The hand cases have alpha = 2, 5, 1 and 4 and
are checked.

Run from the repo root: python vectors/generators/go_so_cfar.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import math
import pathlib
import sys
from fractions import Fraction as Fr

TOL = {"abs": 0.0, "rel": 1e-13}
cases = []


def probability(p, q, a, greatest):
    def terms(u, v):
        return sum(Fr(math.comb(u + j - 1, j) * u**u * v**j) / (u + v + a) ** (u + j)
                   for j in range(v))

    so = terms(p, q) + terms(q, p)
    if not greatest:
        return so
    return (Fr(p) / (p + a)) ** p + (Fr(q) / (q + a)) ** q - so


def bisect(below):
    # the smallest a in (0, inf) with below(a), to 2^-80 relative; below is monotone
    lo, hi = Fr(0), Fr(1)
    while not below(hi):
        lo, hi = hi, 2 * hi
    while hi - lo > hi / 2**80:
        mid = (lo + hi) / 2
        if below(mid):
            hi = mid
        else:
            lo = mid
    return hi


def cfar(x, guard, train, pfa, greatest):
    y = [Fr(v) for v in x]
    target = Fr(pfa)
    thresholds, detections, alphas = [], [], {}
    for n in range(len(y)):
        left = y[max(n - guard - train, 0):max(n - guard, 0)]
        right = y[n + guard + 1:n + guard + train + 1]
        p, q = min(len(left), len(right)), max(len(left), len(right))
        if (p, q) not in alphas:
            if p == 0:  # (1 + m)^q = 1/pfa
                alphas[p, q] = bisect(lambda m, q=q: (1 + m) ** q * target >= 1)
            else:
                alphas[p, q] = bisect(
                    lambda a, p=p, q=q: probability(p, q, a, greatest) < target)
        if p == 0:
            t = alphas[p, q] * (sum(left) + sum(right))
        else:
            means = (sum(left) / len(left), sum(right) / len(right))
            t = alphas[p, q] * (max(means) if greatest else min(means))
        # past 2^1000 kept exact, to be scaled before it is rounded (ADR 0707)
        thresholds.append(float(t) if t < 2**1000 else t)
        if y[n] > t:
            detections.append(n)
    return thresholds, detections


def scaled(v, shift):
    return math.ldexp(v, shift) if isinstance(v, float) else float(v * Fr(2) ** shift)


def add(cid, x, guard, train, pfa, why, shift=0, ops=("go", "so")):
    out = {}
    for name, greatest in (("go", True), ("so", False)):
        if name not in ops:
            continue
        thresholds, detections = cfar(x, guard, train, pfa, greatest)
        cases.append({"id": f"{name}_cfar.{cid}", "op": f"{name}_cfar",
                      "args": {"power": [math.ldexp(v, shift) for v in x], "guard": guard,
                               "train": train, "pfa": pfa},
                      "expected": {"thresholds": [scaled(v, shift) for v in thresholds],
                                   "detections": detections},
                      "tol": TOL, "source": why})
        out[name] = thresholds, detections
    return out


assert probability(1, 1, Fr(2), True) == Fr(1, 6) and probability(1, 1, Fr(2), False) == Fr(1, 2)
assert probability(2, 2, Fr(4), True) == Fr(5, 144)
assert probability(2, 2, Fr(4), False) == Fr(3, 16)
r = add("one_a_side", [1.0, 1.0, 1.0, 5.0, 1.0, 1.0, 1.0], 0, 1, 1 / 6,
        "one cell a side: greatest-of 2/((1 + a)(2 + a)) = 1/6 at a = 2; one side at the ends: "
        "1/pfa - 1 = 5")
assert r["go"][1] == [3] and [round(v, 12) for v in r["go"][0]] == [5, 2, 10, 2, 10, 2, 5], r
r = add("one_a_side_half", [1.0, 3.0, 1.0, 5.0, 1.0], 0, 1, 0.5,
        "one cell a side: smallest-of 2/(2 + a) = 1/2 at a = 2; one side at the ends: 1")
assert r["so"][1] == [1, 3] and [round(v, 12) for v in r["so"][0]] == [3, 2, 6, 2, 5], r
r = add("two_a_side", [1.0] * 9, 0, 2, 5 / 144,
        "two cells a side: greatest-of 2 (4/(2+a)^2 - 4/(4+a)^2 - 16/(4+a)^3) = 5/144 at a = 4")
assert round(r["go"][0][4], 12) == 4, r
add("ones", [1.0] * 11, 1, 3, 0.02,
    "every training cell 1, so each threshold is its multiplier; sides of 0 to 3 cells")
add("mixed", [0.25, 1.5, 3.0, 0.75, 0.5, 0.125, 6.0, 2.25, 0.375, 2.5, 1.25, 0.75, 0.0, 1.5],
    1, 3, 0.01, "fourteen dyadic powers, guard 1, train 3, pfa 0.01")
r = add("clutter_edge", [1.0] * 10 + [100.0] * 10, 0, 4, 1e-3,
        "a step of clutter: smallest-of fires on it, greatest-of does not")
assert r["go"][1] == [] and r["so"][1], r
r = add("close_targets", [1.0] * 8 + [200.0] + [1.0] * 3 + [200.0] + [1.0] * 7, 0, 4, 1e-3,
        "two targets four cells apart: smallest-of finds both, greatest-of neither")
assert r["go"][1] == [] and r["so"][1] == [8, 12], r
add("zeros", [0.0] * 5, 0, 2, 0.5, "all zero: every threshold 0 and nothing above it")
add("huge", [3.0, 2.0, 3.0, 2.0, 12.0, 2.0, 3.0, 2.0, 3.0], 0, 2, 0.1,
    "dyadic powers times 2^1016 (ADR 0700)", shift=1016)
add("tiny", [3.0, 2.0, 3.0, 2.0, 12.0, 2.0, 3.0, 2.0, 3.0], 0, 2, 0.1,
    "the same powers times 2^-1000 (ADR 0700)", shift=-1000)
r = add("subnormal", [7.0, 7.0, 4.0, 7.0, 7.0], 0, 1, 0.5,
        "multiples of 2^-1074: greatest-of puts cell 2's threshold at (sqrt 17 - 3)/2 7 = 3.93, "
        "below its 4; unscaled it would round to 4 (ADR 0700)", shift=-1074)
assert r["go"][1] == [1, 2, 3], r
r = add("huge_multiplier", [1.875] * 3, 0, 1, 1e-308,
        "1.875 x 2^-1000, one cell a side: greatest-of 2/((1 + a)(2 + a)) = pfa in the middle; "
        "one side at the ends: 1/pfa - 1 = 1e308, past 2^1023, its threshold about 3.5e7 times "
        "2^-1000 (ADR 0707)", shift=-1000, ops=("go",))
assert abs(r["go"][0][0] / (Fr(10**308) - 1) / Fr(15, 8) - 1) < 1e-15, r
r = add("huge_multiplier", [1.875] * 3, 0, 1, 2e-308,
        "1.875 x 2^-1000, one cell a side: smallest-of 2/(2 + a) = pfa, a = 1e308 - 2, past "
        "2^1023, in the middle; 1/pfa - 1 at the ends (ADR 0707)", shift=-1000, ops=("so",))
assert abs(r["so"][0][1] / (2 / Fr(2e-308) - 2) / Fr(15, 8) - 1) < 1e-15, r
r = add("huge_multiplier_uneven", [1.875] * 7, 0, 3, 1e-308,
        "1.875 x 2^-1000, three cells a side: at cell 1, one cell on one side and three on the "
        "other, the smallest-of multiplier passes 2^1023 (ADR 0963)", shift=-1000, ops=("so",))
assert r["so"][0][1] > 2**1023 * Fr(15, 8), r

SUB3 = math.ldexp(3.0, -1074)
o = add("subnormal_sum", [0.0, SUB3, 0.0, 0.0, 1.0], 0, 1, 1e-30,
    "cell 0's one training cell is 3 x 2^-1074: its threshold is (1/pfa - 1) 3 x 2^-1074, "
    "about 1.5e-293, a normal double; the sum is subnormal (ADR 0708)")
assert abs(o['go'][0][0] / ((1 / 1e-30 - 1) * SUB3) - 1) < 1e-14, o['go'][0][0]
assert abs(o['so'][0][0] / ((1 / 1e-30 - 1) * SUB3) - 1) < 1e-14, o['so'][0][0]

# ADR 0965: each side at its own scale, so smallest-of keeps the small side's mean
r = add("far_below_the_largest", [1e-300] * 4 + [2.0**202] * 4, 0, 2, 0.1,
        "the left sides of cells 2 to 5 are 1e-300s, the right 2^202s: smallest-of takes the "
        "1e-300 mean, and cell 4 is above it; scaled by the record's largest it flushed to 0 (ADR 0965)")
assert all(v > 0 for v in r["so"][0]) and r["so"][1] == [4], r["so"]


def err(cid, why, **args):
    base = {"power": [1.0] * 5, "guard": 0, "train": 2, "pfa": 0.1}
    base.update(args)
    for name in ("go", "so"):
        cases.append({"id": f"{name}_cfar.{cid}", "op": f"{name}_cfar", "args": base,
                      "error": "invalid_argument", "source": why})


err("train_zero", "train must be at least 1", train=0)
err("pfa_one", "pfa must be in (0, 1)", pfa=1.0)
err("too_short", "2 (guard + train) + 1 = 7 cells needed", guard=1)
err("negative", "power must be non-negative", power=[1.0, -1.0, 1.0, 1.0, 1.0])
err("pfa_tiny", "one cell at the ends: 1/pfa - 1 passes the doubles",
    power=[1.0] * 3, train=1, pfa=1e-320)
err("guard_int_max", "2 (guard + train) + 1 cells needed, far more than 5; guard + train "
    "passes a 32-bit int", guard=2**31 - 1)

doc = {
    "schema": 1,
    "suite": "go_so_cfar",
    "description": "Greatest-of and smallest-of CFAR (conventions: Greatest-of and smallest-of "
                   "CFAR; ADR 0700).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "go_so_cfar.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/go_so_cfar.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
