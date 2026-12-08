"""Writes vectors/cases/whittaker_eilers.json, stdlib only.

Whittaker-Eilers smoother (conventions: Whittaker-Eilers smoother; ADR 0715). The trend t
minimises sum (x - t)^2 + lam sum (D t)^2 with D the (n - d) x n difference of order d, so it
solves (I + lam D^T D) t = x. Here that system is built directly from the binomial rows of D and
solved in exact rational arithmetic, independently of the library's cycle form. With weights w
(ADR 0720) it minimises sum w (x - t)^2 + lam sum (D t)^2, so (W + lam D^T D) t = W x.

Hand check: x = (0, 1), d = 1, lam = 1. D = [-1, 1], D^T D = [[1, -1], [-1, 1]], so
2 t0 - t1 = 0 and -t0 + 2 t1 = 1, and t = (1/3, 2/3). Weighted: x = (0, 5, 1), w = (1, 0, 1), d = 1,
lam = 1. W + D^T D is tridiagonal (-1, 2, -1), its inverse (1/4)[[3, 2, 1], [2, 4, 2], [1, 2, 3]],
so t = (1, 2, 3)/4 times W x = (0, 0, 1), and the gap's 5 has no effect.

Run from the repo root: python vectors/generators/whittaker_eilers.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import math
import pathlib
import sys
from fractions import Fraction as Fr

TOL = {"abs": 1e-12, "rel": 1e-10}


def trend(x, lam, d, w=None):
    n = len(x)
    lam = Fr(lam)
    if w is not None and (lam == 0 or n <= d):
        # no difference to smooth: the samples are a minimiser, and the one the convention returns
        return [Fr(v) for v in x]
    w = [Fr(1)] * n if w is None else [Fr(v) for v in w]
    m = [[w[i] if i == j else Fr(0) for j in range(n)] for i in range(n)]
    row = {j: (-1) ** (d - j) * math.comb(d, j) for j in range(d + 1)}
    for k in range(n - d):
        for i, a in row.items():
            for j, b in row.items():
                m[k + i][k + j] += lam * a * b
    b = [w[i] * Fr(x[i]) for i in range(n)]
    for col in range(n):
        for r in range(col + 1, n):
            f = m[r][col] / m[col][col]
            if f:
                m[r] = [p - f * q for p, q in zip(m[r], m[col])]
                b[r] -= f * b[col]
    t = [Fr(0)] * n
    for i in range(n - 1, -1, -1):
        t[i] = (b[i] - sum(m[i][j] * t[j] for j in range(i + 1, n))) / m[i][i]
    return t


assert trend([0, 1], 1, 1) == [Fr(1, 3), Fr(2, 3)]
assert trend([0, 5, 1], 1, 1, [1, 0, 1]) == [Fr(1, 4), Fr(1, 2), Fr(3, 4)]

cases = []


def add(cid, x, lam, d, why, tol=TOL):
    t = trend(x, lam, d)
    args = {"samples": [float(v) for v in x], "smoothing": float(lam)}
    if d is not None:
        args["order"] = d
    cases.append({"id": f"whittaker_eilers.{cid}", "op": "whittaker_eilers", "args": args,
                  "expected": [float(v) for v in t], "tol": tol, "source": why})
    return t


def add_weighted(cid, x, w, lam, d, why, tol=TOL):
    t = trend(x, lam, d, w)
    args = {"samples": [float(v) for v in x], "smoothing": float(lam), "order": d,
            "weights": [float(v) for v in w]}
    cases.append({"id": f"whittaker_eilers.{cid}", "op": "whittaker_eilers", "args": args,
                  "expected": [float(v) for v in t], "tol": tol, "source": why})
    return t


def add_default(cid, x, lam, why, tol=TOL):
    t = trend(x, lam, 2)
    cases.append({"id": f"whittaker_eilers.{cid}", "op": "whittaker_eilers",
                  "args": {"samples": [float(v) for v in x], "smoothing": float(lam)},
                  "expected": [float(v) for v in t], "tol": tol, "source": why})


mixed = [0.5, 1.25, -0.75, 2.0, 1.5, 0.25, -1.0, 0.75, 1.75, -0.5, 0.0, 1.0]
add("hand_two", [0.0, 1.0], 1.0, 1, "hand derivation above: (1/3, 2/3)")
add_default("default_order", mixed, 1600.0, "order omitted: 2, the Hodrick-Prescott trend, exact")
add("first_order", mixed, 10.0, 1, "order 1 (a smoothed step), exact solve")
add("first_order_small", mixed[:7], 0.375, 1, "order 1, lam below 1, exact solve")
quad = [0.5 * k * k - 3.0 * k + 2.0 for k in range(10)]
assert add("third_order_quadratic", quad, 1e6, 3, "a quadratic has no third difference: t = x") \
    == quad
add("third_order", mixed, 50.0, 3, "order 3, exact solve")
add("third_order_small", mixed, 0.125, 3, "order 3, lam below 1, exact solve")
add("fourth_order", mixed, 1e4, 4, "order 4, exact solve")
add("fifth_order", mixed[:10], 1e-6, 5, "order 5, small lam, exact solve")
wiggle = [((-1) ** k) * (1.0 + k / 8) for k in range(24)]
add("max_order", wiggle, 1e3, 6,
    "order 6, the largest before ADR 0739, exact solve (ADRs 0715, 0731)", tol={"abs": 1e-12, "rel": 0.0})
wave = [abs(k % 60 - 30) / 16 + ((k * 37) % 11 - 5) / 8 for k in range(300)]
add("long_large_lam", wave, 1e12, 2, "n = 300, lam = 1e12: the cycle form's error grows with lam "
    "and n, the rotations' much less (ADR 0731); exact solve", tol={"abs": 1e-11, "rel": 0.0})
add("sixth_order_large_lam", wave[:120], 1e8, 6, "order 6, n = 120, lam = 1e8, exact solve; to "
    "1e-9: the rotations still lose about 4 digits here (ADR 0731)", tol={"abs": 1e-9, "rel": 0.0})
add("tenth_order", wiggle, 1e3, 10, "order 10, the largest, exact solve (ADR 0739)",
    tol={"abs": 1e-11, "rel": 0.0})
add("tenth_order_small", mixed, 0.5, 10, "order 10, lam below 1, exact solve (ADR 0739)",
    tol={"abs": 1e-14, "rel": 0.0})
add("seventh_order_large_lam", wave[:120], 1e8, 7, "order 7, n = 120, lam = 1e8, exact solve "
    "(ADR 0739)", tol={"abs": 1e-10, "rel": 0.0})
add("long_huger_lam", wave, 1e14, 2, "n = 300, lam = 1e14: the I/sqrt(lam) rows still move the "
    "trend by about 5e-9 from the line (ADR 0731); exact solve", tol={"abs": 1e-11, "rel": 0.0})
add("fourth_order_huge_lam", wave[:120], 1e13, 4, "order 4, n = 120, lam = 1e13: 3.5e-4 from the "
    "cubic (ADR 0731); exact solve, to 1e-9", tol={"abs": 1e-9, "rel": 0.0})
add("largest_lam", wave[:60], 1.7976931348623157e308, 2, "lam = the largest double: the trend is "
    "the line to rounding (ADR 0731); exact solve", tol={"abs": 1e-12, "rel": 0.0})
add("order_equals_length", [1.0, -2.0, 0.5], 5.0, 3, "n = order: no difference, t = x")
add("order_above_length", [1.0, -2.0], 5.0, 3, "n < order: t = x")
add("no_smoothing", mixed[:5], 0.0, 3, "lam = 0: t = x")
add("zeros", [0.0, 0.0, 0.0, 0.0], 3.0, 1, "all zero: zeros")
pos = [2.0, 3.5, 2.5, 4.0, 3.75, 5.0, 4.5]
add("huge_scale", [v * 2.0**1000 for v in pos], 3.0, 3, "x near 2^1001: t scales with x, exact",
    tol={"abs": 0.0, "rel": 1e-12})
add("tiny_scale", [v * 2.0**-1000 for v in pos], 3.0, 3, "x near 2^-999: t scales with x, exact",
    tol={"abs": 0.0, "rel": 1e-12})

add_weighted("weighted_hand", [0.0, 5.0, 1.0], [1.0, 0.0, 1.0], 1.0, 1,
             "hand derivation above: (1, 2, 3)/4, the gap's sample ignored")
gappy = [1.0, 1.0, 0.0, 0.0, 2.0, 0.5, 1.0, 1.0, 0.0, 1.0, 1.5, 1.0]
add_weighted("weighted_gaps", mixed, gappy, 1600.0, 2, "order 2 with gaps and unequal weights, "
             "exact solve of (W + lam D^T D) t = W x")
add_weighted("weighted_small_lam", mixed, gappy, 0.375, 3, "order 3, lam below 1, exact solve")
add_weighted("weighted_ones", mixed[:8], [1.0] * 8, 10.0, 1, "unit weights: the unweighted "
             "trend, exact solve")
add_weighted("weighted_two_points", [0.0, 7.0, 7.0, 1.0], [1.0, 0.0, 0.0, 1.0], 1e3, 1,
             "order 1, two weights, the gaps interpolated, exact solve")
add_weighted("weighted_lam_zero", [1.0, 2.0, 4.0], [0.0, 0.0, 0.0], 0.0, 2, "lam = 0: t = x, "
             "whatever the weights")
add_weighted("weighted_huge_scale", [v * 2.0**1000 for v in pos], [1.0, 0.5, 0.0, 2.0, 1.0, 0.0,
             1.0], 3.0, 2, "x near 2^1001 with gaps: t scales with x, exact",
             tol={"abs": 0.0, "rel": 1e-12})

add_weighted("weighted_huge_lam", [1.0, 2.0, 0.5, 3.0, 2.5, 1.0], [1.0, 1.0] + [0.0] * 4, 1e300,
             2, "lam/w = 1e300: within 1e-290 of the line 1 + k through the two weighted "
             "samples, exact solve (ADR 0721)")
add_weighted("weighted_tiny_weights", [1.0, 2.0, 0.0, 3.0], [1e-200] * 4, 1.0, 1,
             "w = 1e-200 against lam = 1: W + lam D^T D is singular in doubles, the least-squares "
             "form is not; exact solve, within 1e-190 of the mean (ADR 0721)")
add_weighted("weighted_tenth_order", mixed, [1.0, 1.0, 0.0, 2.0, 0.5, 1.0, 1.0, 0.25, 1.0, 1.0,
             1.5, 1.0], 1e3, 10, "order 10, a gap and unequal weights, exact solve (ADR 0739)", tol={"abs": 1e-11, "rel": 0.0})
add_weighted("weighted_order_four_large_lam", mixed, gappy, 1e12, 4, "order 4 at lam = 1e12 "
             "with gaps, exact solve (ADR 0721)", tol={"abs": 1e-11, "rel": 1e-10})
tiny = [5e-324 * k for k in range(1, 7)]
assert tiny == [k * 2.0**-1074 for k in range(1, 7)]
add_weighted("weighted_subnormal_ratios", [1.0, 2.0, 0.5, 3.0, 2.5, 1.0], tiny,
             1.7976931348623157e308, 1, "sqrt(w/lam) near 2^-1049, below the normal doubles: exact "
             "solve, within 1e-600 of the weighted mean 37/21 (ADR 0724)", tol={"abs": 0.0,
             "rel": 1e-14})
add_weighted("weighted_subnormal_extrapolated", mixed, [0.0] * 10 + [5e-324] * 2,
             1.7976931348623157e308, 2, "only the last two weights above 0, sqrt(w/lam) near "
             "2^-1049: the line through those samples extrapolated back, exact solve (ADR 0724)",
             tol={"abs": 1e-13, "rel": 1e-13})
add_weighted("weighted_largest_ratio", [1.0, 2.0, 0.5], [2.0**1023] * 3, 2.0**-978, 1,
             "sqrt(w/lam) = sqrt(2) 2^1000, the largest exponent allowed: exact solve, within "
             "2^-2000 of the samples (ADRs 0723, 0724)")


def err(cid, why, **args):
    cases.append({"id": f"whittaker_eilers.{cid}", "op": "whittaker_eilers", "args": args,
                  "error": "invalid_argument", "source": why})


ok = [1.0, 2.0, 0.0, 3.0]
err("order_zero", "order below 1", samples=ok, smoothing=1.0, order=0)
err("order_too_high", "order above 10 (ADR 0739)", samples=ok, smoothing=1.0, order=11)
err("negative_smoothing", "smoothing below 0", samples=ok, smoothing=-1.0, order=1)
err("inf_smoothing", "smoothing not finite", samples=ok, smoothing="inf", order=1)
err("empty", "no samples", samples=[], smoothing=1.0, order=1)
err("nan_sample", "a NaN sample", samples=[1.0, "nan", 0.0], smoothing=1.0, order=1)
err("weights_short", "fewer weights than samples", samples=ok, smoothing=1.0, order=1,
    weights=[1.0, 1.0, 1.0])
err("weights_negative", "a weight below 0", samples=ok, smoothing=1.0, order=1,
    weights=[1.0, -1.0, 1.0, 1.0])
err("weights_nan", "a NaN weight", samples=ok, smoothing=1.0, order=1,
    weights=[1.0, "nan", 1.0, 1.0])
err("too_few_weights", "fewer weights above 0 than the order: the trend is not unique",
    samples=ok, smoothing=1.0, order=2, weights=[0.0, 0.0, 3.0, 0.0])
err("weights_too_large", "w/lam about 2^2097: sqrt(w/lam) above 2^1001 (ADR 0721)",
    samples=ok, smoothing=5e-324, order=1, weights=[1e308] * 4)
err("weights_just_too_large", "w = 2^1023 against lam = 2^-979: half the exponents' "
    "difference of sqrt(w/lam) is 1001, above 1000 (ADRs 0723, 0724)", samples=[1.0, 2.0, 0.5],
    smoothing=2.0**-979, order=1, weights=[2.0**1023] * 3)
err("unweighted_trend_too_large", "at lam = 1e300 the order-2 trend of (0, 0, a, a) is its "
    "least-squares line, 1.1a = 1.87e308 at k = 3 for a = 1.7e308, past the largest double "
    "(ADR 0725)", samples=[0.0, 0.0, 1.7e308, 1.7e308], smoothing=1e300, order=2)
err("trend_too_large", "the line through (0, 0) and (1, 1e308), to which lam/w = 1e300 holds "
    "the trend, is 2e308 at k = 2, past the largest double (ADR 0723)",
    samples=[0.0, 1e308, 5.0, 5.0], smoothing=1e300, order=2, weights=[1.0, 1.0, 0.0, 0.0])

check = "--check" in sys.argv[1:]
doc = {"schema": 1, "suite": "whittaker_eilers",
       "description": "Whittaker-Eilers smoother (conventions: Whittaker-Eilers smoother; "
                      "ADRs 0715, 0720, 0721, 0723, 0724, 0725, 0731, 0739).",
       "cases": cases}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "whittaker_eilers.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if check:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/whittaker_eilers.py")
    print(f"{out} is up to date")
else:
    out.write_text(text, encoding="utf-8", newline="\n")
    print(f"wrote {out} ({len(cases)} cases)")
