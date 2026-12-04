"""Writes vectors/cases/whittaker_eilers_cv.json, stdlib only.

Leave-one-out cross-validation of the Whittaker-Eilers smoother (conventions: Whittaker-Eilers
cross-validation; ADR 0726). The score is sqrt(mean(e^2)), e[i] = x[i] minus the value at i of
the trend fitted with sample i left out. Here each of those n refits is solved directly, as the
trend with weight 0 at i, (W + lam D^T D) t = W x, in exact rational arithmetic, and the square
root is taken in 50-digit decimals. This is the definition, not the library's hat-matrix route.

Hand checks: x = (0, 1), d = 1, lam = 1: leaving out either sample, the refit is the other one, so
e = (-1, 1) and the score is 1. x = (0, 3, 0), d = 1, lam = 1: leaving out the middle the refit is
(0, 0, 0), e = 3; leaving out the first, t0 = t1 and (3 - t1)^2 + t2^2 + (t2 - t1)^2 is least at
t1 = 2, t2 = 1, so e = -2, and the last is the mirror image: the score is sqrt(17/3).

Run from the repo root: python vectors/generators/whittaker_eilers_cv.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import math
import pathlib
import random
import sys
from decimal import Decimal, getcontext
from fractions import Fraction as Fr

getcontext().prec = 50
TOL = {"abs": 1e-13, "rel": 1e-10}


def refit(x, lam, d, left):
    n = len(x)
    lam = Fr(lam)
    w = [Fr(0) if i == left else Fr(1) for i in range(n)]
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
    return t[left]


def score(x, lam, d):
    n = len(x)
    s = sum((Fr(x[i]) - refit(x, lam, d, i)) ** 2 for i in range(n)) / n
    return Decimal(s.numerator) / Decimal(s.denominator)


assert score([0, 1], 1, 1) == 1
assert score([0, 3, 0], 1, 1) == Decimal(17) / 3

cases = []


def add(cid, x, lam, d, why, tol=TOL):
    s = score(x, lam, d).sqrt()
    args = {"samples": [float(v) for v in x], "smoothing": float(lam), "order": d}
    cases.append({"id": f"whittaker_eilers_cv.{cid}", "op": "whittaker_eilers_cv", "args": args,
                  "expected": float(s), "tol": tol, "source": why})


add("hand_two", [0.0, 1.0], 1.0, 1, "each sample predicted by the other: e = (-1, 1), score 1, "
    "by hand", tol={"abs": 0.0, "rel": 1e-15})
add("hand_three", [0.0, 3.0, 0.0], 1.0, 1, "refits (0, 0, 0) and (2, 2, 1) and its mirror: "
    "score sqrt(17/3), by hand", tol={"abs": 0.0, "rel": 1e-15})
rng = random.Random(726)
noisy = [round(math.sin(k / 3) + rng.uniform(-0.5, 0.5), 6) for k in range(16)]
for d in range(1, 7):
    for lam in (1e-3, 1.0, 50.0, 1e6):
        tol = TOL if d <= 4 or lam < 1e6 else {"abs": 1e-12, "rel": 1e-8}
        add(f"order{d}_lam{lam:g}", noisy, lam, d, "16 noisy samples of sin(k/3): exact "
            "leave-one-out refits", tol)
add("minimal_length", [0.5, -1.0, 2.0, 0.25], 3.0, 3, "n = d + 1, each refit through 3 samples: "
    "exact leave-one-out refits")
add("line_order2", [0.5 * k - 2.0 for k in range(10)], 40.0, 2, "a line, kept by every refit of "
    "order 2: score 0, exact", tol={"abs": 1e-13, "rel": 0.0})
add("zeros", [0.0] * 5, 3.0, 2, "all samples 0: score 0", tol={"abs": 0.0, "rel": 0.0})
add("lam_just_above_1", noisy[:10], 1.0000000000000002, 2, "the system's form changes above "
    "lam = 1: exact leave-one-out refits")
huge = [v * 2.0**1000 for v in noisy[:10]]
add("huge_scale", huge, 5.0, 2, "samples near 2^1000: exact leave-one-out refits",
    tol={"abs": 0.0, "rel": 1e-10})
tiny = [v * 2.0**-1060 for v in noisy[:10]]
add("tiny_scale", tiny, 5.0, 2, "samples near 2^-1060, subnormal: exact leave-one-out refits",
    tol={"abs": 0.0, "rel": 1e-10})


def err(cid, why, **args):
    cases.append({"id": f"whittaker_eilers_cv.{cid}", "op": "whittaker_eilers_cv", "args": args,
                  "error": "invalid_argument", "source": why})


ok = [1.0, 2.0, 0.5, 3.0]
err("zero_smoothing", "smoothing must be above 0: every sample is its own trend, so leaving one "
    "out is undefined", samples=ok, smoothing=0.0, order=1)
err("negative_smoothing", "smoothing below 0", samples=ok, smoothing=-1.0, order=1)
err("inf_smoothing", "smoothing must be finite", samples=ok, smoothing="inf", order=1)
err("nan_smoothing", "smoothing must be finite", samples=ok, smoothing="nan", order=1)
err("too_short", "n = d: no difference to smooth", samples=[1.0, 2.0], smoothing=1.0, order=2)
err("empty", "samples must not be empty", samples=[], smoothing=1.0, order=1)
err("nan_sample", "samples must be finite", samples=[1.0, "nan", 0.5], smoothing=1.0, order=1)
err("order_zero", "order below 1", samples=ok, smoothing=1.0, order=0)
err("order_too_high", "order above 6", samples=ok * 3, smoothing=1.0, order=7)
big = 1.7976931348623157e308
err("score_too_large", "alternating samples at the largest double, order 3, lam = 1e6: each "
    "sample left out is predicted from a near-quadratic through the rest, and the score is about "
    "2.28 times the samples (exact refits at unit scale), past the largest double",
    samples=[big, -big, big, -big, big, -big], smoothing=1e6, order=3)
assert score([1, -1, 1, -1, 1, -1], 1e6, 3).sqrt() > Decimal("1.0000001")

check = "--check" in sys.argv[1:]
doc = {"schema": 1, "suite": "whittaker_eilers_cv",
       "description": "Leave-one-out cross-validation of the Whittaker-Eilers smoother "
                      "(conventions: Whittaker-Eilers cross-validation; ADR 0726).",
       "cases": cases}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "whittaker_eilers_cv.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if check:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/whittaker_eilers_cv.py")
    print(f"{out} is up to date")
else:
    out.write_text(text, encoding="utf-8", newline="\n")
    print(f"wrote {out} ({len(cases)} cases)")
