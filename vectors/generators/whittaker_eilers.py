"""Writes vectors/cases/whittaker_eilers.json, stdlib only.

Whittaker-Eilers smoother (conventions: Whittaker-Eilers smoother; ADR 0715). The trend t
minimises sum (x - t)^2 + lam sum (D t)^2 with D the (n - d) x n difference of order d, so it
solves (I + lam D^T D) t = x. Here that system is built directly from the binomial rows of D and
solved in exact rational arithmetic, independently of the library's cycle form.

Hand check: x = (0, 1), d = 1, lam = 1. D = [-1, 1], D^T D = [[1, -1], [-1, 1]], so
2 t0 - t1 = 0 and -t0 + 2 t1 = 1, and t = (1/3, 2/3).

Run from the repo root: python vectors/generators/whittaker_eilers.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import math
import pathlib
import sys
from fractions import Fraction as Fr

TOL = {"abs": 1e-12, "rel": 1e-10}


def trend(x, lam, d):
    n = len(x)
    lam = Fr(lam)
    m = [[Fr(int(i == j)) for j in range(n)] for i in range(n)]
    row = {j: (-1) ** (d - j) * math.comb(d, j) for j in range(d + 1)}
    for k in range(n - d):
        for i, a in row.items():
            for j, b in row.items():
                m[k + i][k + j] += lam * a * b
    b = [Fr(v) for v in x]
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

cases = []


def add(cid, x, lam, d, why, tol=TOL):
    t = trend(x, lam, d)
    args = {"samples": [float(v) for v in x], "smoothing": float(lam)}
    if d is not None:
        args["order"] = d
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
add("max_order", wiggle, 1e3, 6, "order 6, the largest, exact solve; to 1e-10, since order 6 "
    "loses about 5 digits at this lam (ADR 0715)", tol={"abs": 1e-10, "rel": 1e-10})
add("order_equals_length", [1.0, -2.0, 0.5], 5.0, 3, "n = order: no difference, t = x")
add("order_above_length", [1.0, -2.0], 5.0, 3, "n < order: t = x")
add("no_smoothing", mixed[:5], 0.0, 3, "lam = 0: t = x")
add("zeros", [0.0, 0.0, 0.0, 0.0], 3.0, 1, "all zero: zeros")
pos = [2.0, 3.5, 2.5, 4.0, 3.75, 5.0, 4.5]
add("huge_scale", [v * 2.0**1000 for v in pos], 3.0, 3, "x near 2^1001: t scales with x, exact",
    tol={"abs": 0.0, "rel": 1e-12})
add("tiny_scale", [v * 2.0**-1000 for v in pos], 3.0, 3, "x near 2^-999: t scales with x, exact",
    tol={"abs": 0.0, "rel": 1e-12})


def err(cid, why, **args):
    cases.append({"id": f"whittaker_eilers.{cid}", "op": "whittaker_eilers", "args": args,
                  "error": "invalid_argument", "source": why})


ok = [1.0, 2.0, 0.0, 3.0]
err("order_zero", "order below 1", samples=ok, smoothing=1.0, order=0)
err("order_too_high", "order above 6", samples=ok, smoothing=1.0, order=7)
err("negative_smoothing", "smoothing below 0", samples=ok, smoothing=-1.0, order=1)
err("inf_smoothing", "smoothing not finite", samples=ok, smoothing="inf", order=1)
err("empty", "no samples", samples=[], smoothing=1.0, order=1)
err("nan_sample", "a NaN sample", samples=[1.0, "nan", 0.0], smoothing=1.0, order=1)

check = "--check" in sys.argv[1:]
doc = {"schema": 1, "suite": "whittaker_eilers",
       "description": "Whittaker-Eilers smoother (conventions: Whittaker-Eilers smoother; "
                      "ADR 0715).",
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
