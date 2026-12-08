"""Writes vectors/cases/whittaker_eilers_cv.json, stdlib only.

Leave-one-out cross-validation of the Whittaker-Eilers smoother (conventions: Whittaker-Eilers
cross-validation; ADR 0726). The score is sqrt(mean(e^2)), e[i] = x[i] minus the value at i of
the trend fitted with sample i left out. Here each of those n refits is solved directly, as the
trend with weight 0 at i, (W + lam D^T D) t = W x, in exact rational arithmetic, and the square
root is taken in 50-digit decimals. This is the definition, not the library's hat-matrix route.
With weights (ADR 0746) each sample with a weight above 0 is left out the same way, the rest keep
their weights, and the score is sqrt(sum(w e^2) / sum(w)).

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


def refit(x, lam, d, left, wts=None):
    n = len(x)
    lam = Fr(lam)
    w = [Fr(0) if i == left else Fr(1 if wts is None else wts[i]) for i in range(n)]
    m = [[w[i] if i == j else Fr(0) for j in range(n)] for i in range(n)]
    row = {j: (-1) ** (d - j) * math.comb(d, j) for j in range(d + 1)}
    for k in range(n - d):
        for i, a in row.items():
            for j, b in row.items():
                m[k + i][k + j] += lam * a * b
    b = [w[i] * Fr(x[i]) for i in range(n)]
    # the matrix is banded, d on each side of the diagonal, and elimination keeps the band
    for col in range(n):
        top = min(n, col + d + 1)
        for r in range(col + 1, top):
            f = m[r][col] / m[col][col]
            if f:
                for j in range(col, top):
                    m[r][j] -= f * m[col][j]
                b[r] -= f * b[col]
    t = [Fr(0)] * n
    for i in range(n - 1, -1, -1):
        t[i] = (b[i] - sum(m[i][j] * t[j] for j in range(i + 1, min(n, i + d + 1)))) / m[i][i]
    return t[left]


def score(x, lam, d, wts=None):
    n = len(x)
    w = [Fr(1 if wts is None else v) for v in (wts or [1] * n)]
    s = sum(w[i] * (Fr(x[i]) - refit(x, lam, d, i, wts)) ** 2 for i in range(n) if w[i]) / sum(w)
    return Decimal(s.numerator) / Decimal(s.denominator)


assert score([0, 1], 1, 1) == 1
assert score([0, 3, 0], 1, 1) == Decimal(17) / 3
assert score([0, 3, 0], 1, 1, [1, 2, 1]) == Decimal(738) / 100

cases = []


def add(cid, x, lam, d, why, tol=TOL, w=None):
    s = score(x, lam, d, w).sqrt()
    args = {"samples": [float(v) for v in x], "smoothing": float(lam), "order": d}
    if w is not None:
        args["weights"] = [float(v) for v in w]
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
        add(f"order{d}_lam{lam:g}", noisy, lam, d, "16 noisy samples of sin(k/3): exact "
            "leave-one-out refits")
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

# weighted (ADR 0746)
add("weighted_hand", [0.0, 3.0, 0.0], 1.0, 1, "w = (1, 2, 1): refits 0 and (12/5, 12/5, 6/5) "
    "and its mirror, score sqrt(738)/10, by hand", tol={"abs": 0.0, "rel": 1e-15},
    w=[1.0, 2.0, 1.0])
add("weighted_one_more_than_order", [1.0, 9.0, 4.0], 2.0, 1, "w = (3, 0, 1), d = 1: each "
    "scored sample predicted by the other, errors -3 and 3, score 3, by hand",
    tol={"abs": 0.0, "rel": 1e-15}, w=[3.0, 0.0, 1.0])
wts = [round(rng.uniform(0.2, 3.0), 3) for _ in range(16)]
for k in (3, 4, 10):
    wts[k] = 0.0
for d in range(1, 7):
    for lam in (1e-3, 1.0, 50.0, 1e6):
        tol = TOL if d <= 4 or lam < 1e6 else {"abs": 1e-12, "rel": 1e-8}
        add(f"weighted_order{d}_lam{lam:g}", noisy, lam, d, "16 noisy samples of sin(k/3), "
            "uneven weights and three gaps: exact leave-one-out refits", tol, wts)
ones = [1.0] * 16
for lam in (1e-12, 1e10):
    add(f"weights_one_order6_lam{lam:g}", noisy, lam, 6, "weights 1, order 6: h near 1 at small "
        "lam, a trend near a polynomial at large: exact leave-one-out refits", w=ones)
for cid, lo, hi in (("both", 3, 12), ("start", 5, 16), ("end", 0, 9)):
    add(f"end_gaps_{cid}", noisy, 1e10, 6, f"weights 1 on samples {lo} to {hi - 1} of 16, gaps "
        "elsewhere, order 6: exact leave-one-out refits (ADR 0750)",
        w=[1.0 if lo <= k < hi else 0.0 for k in range(16)])
for cid, w, lam in (("subnormal", 1e-310, 1.0), ("least", 5e-324, 1e300)):
    add(f"weights_far_below_smoothing_{cid}", [1.0, 2.0, 0.5, 3.0, 1.5], lam, 2, f"weights {w:g}, "
        f"lambda {lam:g}: exact leave-one-out refits (ADR 0751)", w=[w] * 5)
spread = [0.3, -1.2, 0.8, 2.1, -0.4, 1.7, -2.2, 0.9, 0.1, -1.5, 1.1, -0.6, 0.5]
for heavy, order, lam in ((2, 6, 1e10), (4, 6, 1e6), (4, 4, 1e10)):
    add(f"weights_over_sixteen_decades_{heavy}_{order}", spread, lam, order, f"every {heavy}th "
        f"weight 1e8, the rest 1e-8, lambda {lam:g}: the heavy samples' 1 - h cancels; exact "
        "leave-one-out refits (ADR 0753)", tol={"abs": 0.0, "rel": 1e-12},
        w=[1e8 if k % heavy == 1 else 1e-8 for k in range(13)])
small = [round(rng.gauss(0, 1), 6) * 1e-160 for _ in range(10)]
small[6] = 1.0
add("mean_of_subnormal_terms", small, 1.0, 2, "samples near 1e-160 weighted 1 and one at 1 weighted "
    "1e-315: every term of the mean is subnormal; exact leave-one-out refits (ADR 0752)",
    tol={"abs": 0.0, "rel": 1e-14}, w=[1e-315 if k == 6 else 1.0 for k in range(10)])
add("weights_near_largest_double", noisy[:8], 1.0, 2, "weights from 0.9e308 to 1.7e308, whose "
    "sum is past the doubles: exact leave-one-out refits (ADR 0752)",
    w=[1.7e308, 1.1e308, 1.7e308, 0.9e308, 1.7e308, 1.7e308, 1.3e308, 1.7e308])
add("huge_gap_beside_tiny", [3e-300, -1e-300, 2e-300, 5e-301, 1e300, -2e-300, 1e-300, 4e-300], 3.0,
    2, "1e300 at a gap beside samples near 1e-300: the gap's sample is unused, so it must not "
    "set the scale; exact leave-one-out refits (ADR 0752)", tol={"abs": 0.0, "rel": 1e-13},
    w=[1.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0])
add("weighted_huge_scale", huge, 5.0, 2, "samples near 2^1000, weights and gaps: exact "
    "leave-one-out refits", tol={"abs": 0.0, "rel": 1e-10}, w=wts[:10])
add("weighted_tiny_scale", tiny, 5.0, 2, "samples near 2^-1060, weights and gaps: exact "
    "leave-one-out refits", tol={"abs": 0.0, "rel": 1e-10}, w=wts[:10])
add("weighted_zeros", [0.0] * 5, 3.0, 2, "all samples 0: score 0", tol={"abs": 0.0, "rel": 0.0},
    w=[1.0, 0.0, 2.0, 1.0, 1.0])

# unweighted, solved directly (ADR 0754): 1 - h cancels terms of Z's size
rng40 = random.Random(754)
noisy40 = [round(math.sin(k / 3) + rng40.uniform(-0.5, 0.5), 6) for k in range(40)]
for n, d, lam in ((40, 6, 1e12), (30, 5, 1e10), (40, 3, 1e20)):
    add(f"n{n}_order{d}_lam{lam:g}", noisy40[:n], lam, d, f"{n} noisy samples of sin(k/3), "
        f"lambda {lam:g}: 1 - h cancels; exact leave-one-out refits (ADR 0754)",
        tol={"abs": 0.0, "rel": 1e-12})
# orders 7 to 10, as the trend allows (ADR 0755)
for d in (7, 8, 10):
    for lam in (1.0, 1e6):
        add(f"order{d}_lam{lam:g}", noisy, lam, d, "16 noisy samples of sin(k/3): exact "
            "leave-one-out refits (ADR 0755)", tol={"abs": 0.0, "rel": 1e-10})
        add(f"weighted_order{d}_lam{lam:g}", noisy, lam, d, "16 noisy samples of sin(k/3), "
            "uneven weights and three gaps: exact leave-one-out refits (ADR 0755)",
            tol={"abs": 0.0, "rel": 1e-10}, w=wts)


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
err("order_too_high", "order above 10", samples=ok * 4, smoothing=1.0, order=11)
big = 1.7976931348623157e308
err("score_too_large", "alternating samples at the largest double, order 3, lam = 1e6: each "
    "sample left out is predicted from a near-quadratic through the rest, and the score is about "
    "2.28 times the samples (exact refits at unit scale), past the largest double",
    samples=[big, -big, big, -big, big, -big], smoothing=1e6, order=3)
assert score([1, -1, 1, -1, 1, -1], 1e6, 3).sqrt() > Decimal("1.0000001")

err("weights_length", "weights must be as long as samples", samples=ok, smoothing=1.0,
    order=1, weights=[1.0, 1.0, 1.0])
err("weights_negative", "weights must be at least 0", samples=ok, smoothing=1.0, order=1,
    weights=[1.0, -1.0, 1.0, 1.0])
err("weights_nan", "weights must be finite", samples=ok, smoothing=1.0, order=1,
    weights=[1.0, "nan", 1.0, 1.0])
err("weights_inf", "weights must be finite", samples=ok, smoothing=1.0, order=1,
    weights=[1.0, "inf", 1.0, 1.0])
err("weights_only_order", "only order weights above 0: leaving one out leaves too few to fit",
    samples=ok, smoothing=1.0, order=2, weights=[1.0, 0.0, 0.0, 1.0])
err("weights_too_large", "weights 1e300 against smoothing 1e-305: sqrt(w/lam) near 2^1005, "
    "too large for doubles in the QR solve (ADR 0721)", samples=ok, smoothing=1e-305, order=1,
    weights=[1e300] * 4)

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
