"""Writes vectors/cases/lowess.json, stdlib only.

LOWESS (conventions: LOWESS; ADR 0713), evaluated in exact rational arithmetic straight from the
definition: for each i a weighted least-squares line over the window, solved here through the
2 x 2 normal equations in the absolute index j (the library works with offsets from i), with
tricube weights times bisquare robustness weights; every weight, median and fit is rational.
Exact robustness weights grow too long to compute after two passes, so each is rounded to a
multiple of 2^-256: the fit is continuous in them and moves by about 2^-250 relative.

Hand check: x = (0, 3, 0, 0), span 3, no robustness pass. At i = 0 the window is 0..2, h = 2,
weights (1, 7/8 cubed = 343/512, 0), so the fit is the line through (0, 0) and (1, 3) at 0: 0.
At i = 1, window 0..2, h = 1: weights (0, 1, 0), one point, the value 3. At i = 2, window 1..3,
h = 1: only j = 2 weighs, 0. At i = 3, window 1..3, h = 2: weights (0, 343/512, 1) on
(2, 0), (3, 0): 0. So the fit is (0, 3, 0, 0).

Run from the repo root: python vectors/generators/lowess.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import pathlib
import sys
from fractions import Fraction as Fr

TOL = {"abs": 1e-12, "rel": 1e-10}


def median(v):
    s = sorted(v)
    n = len(s)
    return s[n // 2] if n % 2 else (s[n // 2 - 1] + s[n // 2]) / 2


def round_weight(d):
    # exact weights grow to ~500 000-bit denominators by the third pass; rounded to 2^-256 they
    # move the fit by about 2^-250 relative, far inside the tolerance
    return Fr(round(d * 2**256), 2**256)


def lowess(x, span, iterations=3):
    x = [Fr(v) for v in x]
    n, k = len(x), span
    top = max(abs(v) for v in x)
    delta = [Fr(1)] * n
    for step in range(iterations + 1):
        fit = []
        for i in range(n):
            lo = min(max(i - k // 2, 0), n - k)
            hi = lo + k - 1
            h = max(i - lo, hi - i)
            js = range(lo, hi + 1)
            w = {j: delta[j] * (1 - (Fr(abs(j - i), h)) ** 3) ** 3 for j in js}
            s0 = sum(w.values())
            if s0 == 0:
                fit.append(x[i])
                continue
            s1 = sum(w[j] * j for j in js)
            s2 = sum(w[j] * j * j for j in js)
            t0 = sum(w[j] * x[j] for j in js)
            t1 = sum(w[j] * j * x[j] for j in js)
            det = s0 * s2 - s1 * s1
            if det == 0:
                fit.append(t0 / s0)
                continue
            a = (s2 * t0 - s1 * t1) / det
            b = (s0 * t1 - s1 * t0) / det
            fit.append(a + b * i)
        if step == iterations:
            break
        r = [x[j] - fit[j] for j in range(n)]
        s6 = 6 * median([abs(v) for v in r])
        if s6 <= top * Fr(1, 2**36):
            break
        delta = [round_weight((1 - (v / s6) ** 2) ** 2) if abs(v) < s6 else Fr(0) for v in r]
    return fit


assert lowess([0, 3, 0, 0], 3, 0) == [0, 3, 0, 0]

cases = []


def add(cid, x, span, why, iterations=None, tol=TOL):
    args = {"samples": [float(v) for v in x], "span": span}
    its = 3 if iterations is None else iterations
    if iterations is not None:
        args["iterations"] = iterations
    y = lowess(x, span, its)
    cases.append({"id": f"lowess.{cid}", "op": "lowess", "args": args,
                  "expected": [float(v) for v in y], "tol": tol, "source": why})
    return y


add("hand_four", [0.0, 3.0, 0.0, 0.0], 3, "hand derivation above: (0, 3, 0, 0)", 0)
line = [2.5 - 0.75 * j for j in range(9)]
assert add("line", line, 4, "a straight line is fitted exactly; the passes stop early") == line
add("span_two", [1.0, -2.0, 0.5, 4.0], 2, "span 2: only i itself weighs, the samples back")
wavy = [0.5, 1.25, -0.75, 2.0, 1.5, 0.25, -1.0, 0.75, 1.75, -0.5, 0.0, 1.0, 2.25, 1.5]
add("no_passes", wavy, 5, "odd span, no robustness pass, exact", 0)
add("one_pass", wavy, 5, "odd span, one robustness pass, exact", 1)
add("default_passes", wavy, 6, "even span (window one further left), 3 passes, exact")
add("full_span", wavy[:9], 9, "span N: one window for every i, 3 passes, exact")
ramp = [0.25 * j + (0.5 if j % 3 == 0 else 0.0) for j in range(16)]
ramp[7] = 12.0
add("outlier", ramp, 7, "an outlier at 7 is down-weighted by the passes, exact")
add("outlier_no_pass", ramp, 7, "the same without passes: the outlier pulls the fit, exact", 0)
spiked = [1.0 + 0.5 * j for j in range(12)]
spiked[5] = 9.0
add("early_stop", spiked, 5, "a line with one spike: exact on over half the samples, so the "
    "passes stop after the first fit and the spike stays in, exact")
add("zero_weight", [-2.0, -1.5, -1.5, 2.0, -1.5, -1.5, -1.0], 4,
    "on the second pass every weighted index of the window at 3 has robustness weight 0, so "
    "the value there is the sample, exact", 2)
add("two_samples", [3.0, -1.0], 2, "N = 2, span 2: the samples back")
lone = add("lone_weighted_sample", [39.0, -57.0, 2.0, -3.0, -3.0, -3.0, -1.0, -1.0], 5,
           "after the first fit only sample 3 weighs in the first window (ADR 0727), exact", 1)
assert lone[0] == -3
outliers = [-1.75, 1.5, 2.0, -1.25, 1.5, 32.5, 69.0, -54.25, -28.5, -1.5, 1.75, 2.0, -42.75]
add("many_outliers", outliers, 5, "outliers zero most robustness weights (ADR 0727), exact", 1)
add("zeros", [0.0, 0.0, 0.0], 3, "all zero: zeros")
pos = [2.0, 3.5, 2.5, 4.0, 3.75, 5.0, 4.5, 6.0]
add("huge_scale", [v * 2.0**1000 for v in pos], 5, "x near 2^1002: the fit scales exactly",
    tol={"abs": 0.0, "rel": 1e-10})
add("tiny_scale", [v * 2.0**-1000 for v in pos], 5, "x near 2^-998: the fit scales exactly",
    tol={"abs": 0.0, "rel": 1e-10})


def err(cid, why, **args):
    cases.append({"id": f"lowess.{cid}", "op": "lowess", "args": args,
                  "error": "invalid_argument", "source": why})


err("one_sample", "fewer than 2 samples", samples=[1.0], span=2)
err("empty", "no samples", samples=[], span=2)
err("span_one", "span below 2", samples=[1.0, 2.0, 3.0], span=1)
err("span_long", "span above N", samples=[1.0, 2.0, 3.0], span=4)
err("iterations_negative", "iterations below 0", samples=[1.0, 2.0, 3.0], span=2, iterations=-1)
err("nan", "a NaN sample", samples=[1.0, "nan", 3.0], span=2)

check = "--check" in sys.argv[1:]
doc = {"schema": 1, "suite": "lowess",
       "description": "LOWESS (conventions: LOWESS; ADR 0713).",
       "cases": cases}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "lowess.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if check:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/lowess.py")
    print(f"{out} is up to date")
else:
    out.write_text(text, encoding="utf-8", newline="\n")
    print(f"wrote {out} ({len(cases)} cases)")
