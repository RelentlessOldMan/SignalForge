"""Writes vectors/cases/hodrick_prescott.json, stdlib only.

Hodrick-Prescott trend (conventions: Hodrick-Prescott filter; ADR 0710). The trend t minimises
sum (x - t)^2 + lam sum (t[i] - 2 t[i+1] + t[i+2])^2, so it solves (I + lam D^T D) t = x with D
the (n - 2) x n second difference. Here that system is built directly and solved in exact
rational arithmetic, independently of the library's cycle form. Hand check: x = (0, 1, 0),
lam = 1 gives D^T D = [[1, -2, 1], [-2, 4, -2], [1, -2, 1]] and t = (2, 3, 2)/7.

Run from the repo root: python vectors/generators/hodrick_prescott.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import pathlib
import sys
from fractions import Fraction as Fr

TOL = {"abs": 1e-12, "rel": 1e-10}


def trend(x, lam):
    n = len(x)
    lam = Fr(lam)
    m = [[Fr(int(i == j)) for j in range(n)] for i in range(n)]
    for k in range(n - 2):
        d = {k: 1, k + 1: -2, k + 2: 1}
        for i, a in d.items():
            for j, b in d.items():
                m[i][j] += lam * a * b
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


assert trend([0, 1, 0], 1) == [Fr(2, 7), Fr(3, 7), Fr(2, 7)]

cases = []


def add(cid, x, lam, why, tol=TOL):
    t = trend(x, lam)
    cases.append({"id": f"hodrick_prescott.{cid}", "op": "hodrick_prescott",
                  "args": {"samples": [float(v) for v in x], "smoothing": float(lam)},
                  "expected": [float(v) for v in t], "tol": tol, "source": why})
    return t


add("hand_three", [0.0, 1.0, 0.0], 1.0, "hand derivation above: (2, 3, 2)/7")
line = [-1.0 + 3.0 * k for k in range(8)]
assert add("line", line, 1600.0, "a straight line has no second difference: t = x") == line
assert add("no_smoothing", [1.0, -2.0, 0.5, 4.0], 0.0, "lam = 0: t = x") == [1, -2, 0.5, 4]
add("two_samples", [3.0, -1.0], 100.0, "n = 2: no second difference, t = x")
add("one_sample", [2.5], 100.0, "n = 1: t = x")
mixed = [0.5, 1.25, -0.75, 2.0, 1.5, 0.25, -1.0, 0.75, 1.75, -0.5, 0.0, 1.0]
add("quarterly", mixed, 1600.0, "lam = 1600 (quarterly) on mixed data, exact solve")
add("small_smoothing", mixed[:8], 0.25, "lam = 1/4, below 1, exact solve")
add("one_smoothing", mixed[:7], 1.0, "lam = 1, the boundary of the two forms, exact solve")
up = [1.0 + k / 4 + (k % 3) / 2 for k in range(20)]
add("large_smoothing", up, 1e8, "lam = 1e8, near the least-squares line, exact solve")
add("huge_smoothing", up[:12], 1e15, "lam = 1e15, exact solve")
wave = [abs(k % 60 - 30) / 16 + ((k * 37) % 11 - 5) / 8 for k in range(400)]
add("long_large_smoothing", wave, 1e12, "n = 400, lam = 1e12: the cycle form was off by 3e-10, "
    "the rotations by 4e-12 (ADR 0731); exact solve", tol={"abs": 1e-11, "rel": 0.0})
add("tiny_smoothing", up[:6], 2.0**-1070, "a subnormal lam: t is x to the last bit")
pos = [2.0, 3.5, 2.5, 4.0, 3.75, 5.0, 4.5]
add("huge_scale", [v * 2.0**1000 for v in pos], 3.0, "x near 2^1001: t scales with x, exact",
    tol={"abs": 0.0, "rel": 1e-12})
add("tiny_scale", [v * 2.0**-1000 for v in pos], 3.0, "x near 2^-999: t scales with x, exact",
    tol={"abs": 0.0, "rel": 1e-12})


def err(cid, why, **args):
    cases.append({"id": f"hodrick_prescott.{cid}", "op": "hodrick_prescott", "args": args,
                  "error": "invalid_argument", "source": why})


err("negative_smoothing", "smoothing must be at least 0", samples=[1.0, 2.0, 0.0], smoothing=-1.0)
err("nan_smoothing", "smoothing must be finite", samples=[1.0, 2.0, 0.0], smoothing="nan")
err("inf_smoothing", "smoothing must be finite", samples=[1.0, 2.0, 0.0], smoothing="inf")
err("empty", "samples must not be empty", samples=[], smoothing=1.0)
err("nan_sample", "samples must be finite", samples=[1.0, "nan", 0.0], smoothing=1.0)
err("inf_sample", "samples must be finite", samples=[1.0, "inf", 0.0], smoothing=1.0)
err("trend_too_large", "at lam = 1e300 the trend of (0, 0, a, a) is its least-squares line "
    "-a/10 + 2ak/5 to far below rounding, 1.1a = 1.87e308 at k = 3 for a = 1.7e308, past the "
    "largest double (ADR 0725)", samples=[0.0, 0.0, 1.7e308, 1.7e308], smoothing=1e300)

check = "--check" in sys.argv[1:]
doc = {"schema": 1, "suite": "hodrick_prescott",
       "description": "Hodrick-Prescott trend (conventions: Hodrick-Prescott filter; "
                      "ADRs 0710, 0731).",
       "cases": cases}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "hodrick_prescott.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if check:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/hodrick_prescott.py")
    print(f"{out} is up to date")
else:
    out.write_text(text, encoding="utf-8", newline="\n")
    print(f"wrote {out} ({len(cases)} cases)")
