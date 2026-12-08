"""Writes vectors/cases/lowess.json, stdlib only.

LOWESS (conventions: LOWESS; ADR 0713), evaluated in exact rational arithmetic straight from the
definition: for each i a weighted least-squares line over the window, solved here through the
2 x 2 normal equations in the absolute index j (the library works with offsets from i), with
tricube weights times bisquare robustness weights; every weight, median and fit is rational.
Exact robustness weights grow too long to compute after two passes, so each is rounded to a
multiple of 2^-256: the fit is continuous in them and moves by about 2^-250 relative.

With positions (ADR 0733) the window is Cleveland's: it starts at 0 and slides right while the
position past its far end is nearer to i than its first; the weights are the tricube of the
distance in position over the window's larger distance (taken as 0 where that is 0), the local
polynomial is in the offset in position, and its degree is capped by the number of distinct
positions that weigh. At positions 0, 1, ..., N - 1 this is the window above, asserted below.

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


def solve(a, b):
    # Gauss-Jordan in rationals: exact
    n = len(b)
    m = [row[:] + [v] for row, v in zip(a, b)]
    for c in range(n):
        p = next(r for r in range(c, n) if m[r][c] != 0)
        m[c], m[p] = m[p], m[c]
        for r in range(n):
            if r != c and m[r][c] != 0:
                f = m[r][c] / m[c][c]
                m[r] = [u - f * v for u, v in zip(m[r], m[c])]
    return [m[r][n] / m[r][r] for r in range(n)]


def local_fit(ws, xs, i, degree, pos=None):
    # the weighted least-squares polynomial in the offset j - i (or pos[j] - pos[i]), at offset 0:
    # its constant term; m distinct offsets with weight above 0 fix a degree of m - 1 at most
    # (ADRs 0727, 0728, 0733)
    pts = [(j - i if pos is None else pos[j] - pos[i], w, xs[j]) for j, w in ws.items() if w != 0]
    g = min(degree, len({d for d, _, _ in pts}) - 1)
    a = [[sum(w * Fr(d) ** (p + q) for d, w, _ in pts) for q in range(g + 1)] for p in range(g + 1)]
    b = [sum(w * Fr(d) ** p * v for d, w, v in pts) for p in range(g + 1)]
    return solve(a, b)[0]


def windows(pos, k):
    # Cleveland's sliding rule: start at 0, move right while the position past the far end is
    # nearer to i than the first; ties stay left
    lo, out = 0, []
    for i in range(len(pos)):
        while lo + k < len(pos) and pos[i] - pos[lo] > pos[lo + k] - pos[i]:
            lo += 1
        out.append(lo)
    return out


for nn in range(2, 14):
    for kk in range(2, nn + 1):
        assert windows(list(range(nn)), kk) == [min(max(i - kk // 2, 0), nn - kk)
                                                for i in range(nn)]


def lowess(x, span, iterations=3, degree=1, general=False, pos=None):
    x = [Fr(v) for v in x]
    n, k = len(x), span
    if pos is not None:
        pos = [Fr(v) for v in pos]
        starts = windows(pos, k)
    top = max(abs(v) for v in x)
    delta = [Fr(1)] * n
    for step in range(iterations + 1):
        fit = []
        for i in range(n):
            if pos is None:
                lo = min(max(i - k // 2, 0), n - k)
                hi = lo + k - 1
                h = max(i - lo, hi - i)
                js = range(lo, hi + 1)
                w = {j: delta[j] * (1 - (Fr(abs(j - i), h)) ** 3) ** 3 for j in js}
            else:
                js = range(starts[i], starts[i] + k)
                h = max(pos[i] - pos[js[0]], pos[js[-1]] - pos[i])
                q = {j: abs(pos[j] - pos[i]) / h if h else Fr(0) for j in js}
                w = {j: delta[j] * (1 - q[j] ** 3) ** 3 for j in js}
            s0 = sum(w.values())
            if s0 == 0:
                fit.append(x[i])
                continue
            if pos is not None:
                fit.append(local_fit(w, x, i, degree, pos))
                continue
            if degree != 1 or general:
                fit.append(local_fit(w, x, i, degree))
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


def add(cid, x, span, why, iterations=None, tol=TOL, degree=None, pos=None):
    args = {"samples": [float(v) for v in x], "span": span}
    its = 3 if iterations is None else iterations
    if iterations is not None:
        args["iterations"] = iterations
    if degree is not None:
        args["degree"] = degree
    if pos is not None:
        args["positions"] = [float(v) for v in pos]
    y = lowess(x, span, its, 1 if degree is None else degree, pos=pos)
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
# degree 1 by the general solve too, as a check of local_fit against the 2 x 2 form above
for cid_x in (wavy, ramp, outliers):
    assert lowess(cid_x, 5, 2) == lowess(cid_x, 5, 2, general=True), "degree 1 forms differ"
assert [local_fit({0: Fr(1), 1: Fr(343, 512)}, [Fr(0), Fr(3)], 0, 0)] == [Fr(343, 285)]
assert add("degree0_hand", [0.0, 3.0, 0.0, 0.0], 3, "degree 0, by hand: the weighted means "
           "(343/285, 3, 0, 0) (ADR 0728)", 0, degree=0)[0] == Fr(343, 285)
assert add("degree2_hand", [0.0, 0.0, 1.0, 0.0, 0.0], 5, "degree 2, by hand at 2: the parabola "
           "through (-1, 0), (0, 1), (1, 0) gives 1 (ADR 0728), exact", 0, degree=2)[2] == 1
parabola = [0.5 - 0.25 * j + 0.125 * j * j for j in range(12)]
assert add("degree2_parabola", parabola, 6, "degree 2: a parabola comes back, the passes stop "
           "early (ADR 0728)", degree=2) == parabola
add("degree2_span3", [1.0, -2.0, 0.5, 4.0, -3.0], 3, "degree 2, span 3: at most two samples weigh, "
    "so the line through them, the samples back (ADR 0728)", 0, degree=2)
add("degree2_no_pass", wavy, 7, "degree 2, no robustness pass, exact", 0, degree=2)
add("degree2_passes", wavy, 8, "degree 2, even span, 3 passes, exact", degree=2)
add("degree2_outlier", ramp, 9, "degree 2: the outlier at 7 is down-weighted, exact", degree=2)
add("degree2_outliers", outliers, 6, "degree 2, outliers zero most robustness weights, exact", 1,
    degree=2)
add("degree0_passes", wavy, 5, "degree 0, 2 passes, exact", 2, degree=0)
add("zeros", [0.0, 0.0, 0.0], 3, "all zero: zeros")
pos = [2.0, 3.5, 2.5, 4.0, 3.75, 5.0, 4.5, 6.0]
add("huge_scale", [v * 2.0**1000 for v in pos], 5, "x near 2^1002: the fit scales exactly",
    tol={"abs": 0.0, "rel": 1e-10})
add("tiny_scale", [v * 2.0**-1000 for v in pos], 5, "x near 2^-998: the fit scales exactly",
    tol={"abs": 0.0, "rel": 1e-10})
big = 1.7976931348623157e308
add("near_the_largest_double", [0.8 * big, 0.8 * big, -0.8 * big, 0.8e308], 4, "the fit at 0 is "
    "0.9916 times the largest double, exact (ADR 0729)", 0, tol={"abs": 0.0, "rel": 1e-10})
add("largest_double", [big] * 7, 7, "constant data at the largest double: the fit is the data; "
    "the rotations round it a few ulps past, which is within rounding (ADR 0732)", 0,
    tol={"abs": 0.0, "rel": 1e-14}, degree=0)
add("largest_double_negative", [-big] * 9, 5, "constant data at minus the largest double, "
    "degree 2: the fit is the data (ADR 0732)", tol={"abs": 0.0, "rel": 1e-14}, degree=2)
# one sample below the largest double and six at it, span 6, degree 2, no pass: the exact parabola
# at 2 is past it by 1.2e-14 of it, within the span's rounding 2^-46 + 6 2^-52, so it is the
# largest double (ADR 0734)
within = [1.7976931348620367e308] + [big] * 6
y = lowess(within, 6, 0, 2)
assert 0 < y[2] / Fr(big) - 1 < Fr(2**-46)
cases.append({"id": "lowess.just_within_the_rounding", "op": "lowess",
              "args": {"samples": within, "span": 6, "iterations": 0, "degree": 2},
              "expected": [float(min(v, Fr(big))) for v in y],
              "tol": {"abs": 0.0, "rel": 1e-14},
              "source": "exact generator; the fit at 2 is past the largest double by 1.2e-14 of "
              "it, within the span's rounding 2^-46 + 6 2^-52, so it is that double (ADR 0734)"})
add("degree2_huge", [v * 2.0**1000 for v in pos], 6, "degree 2, x near 2^1002: the fit scales "
    "exactly", tol={"abs": 0.0, "rel": 1e-10}, degree=2)

# positions (ADR 0733)
assert add("positions_hand", [0.0, 3.0, 0.0], 3, "positions (0, 1, 3), by hand: at 0 the weights "
           "(1, (26/27)^3, 0), at 1 ((7/8)^3, 1, 0), at 3 (0, (19/27)^3, 1), each the line through "
           "two samples: (0, 3, 0)", 0, pos=[0.0, 1.0, 3.0]) == [0, 3, 0]
assert add("positions_degree0_hand", [0.0, 3.0, 0.0], 3, "degree 0 at positions (0, 1, 3), by "
           "hand at 0: 3 (26/27)^3 / (1 + (26/27)^3) = 52728/37259", 0, degree=0,
           pos=[0.0, 1.0, 3.0])[0] == Fr(52728, 37259)
assert add("positions_ties", [1.0, 3.0, 5.0, 7.0], 2, "positions (0, 0, 1, 1), span 2: each "
           "window is a tied pair, one distinct position, the mean: (2, 2, 6, 6)", 0,
           pos=[0.0, 0.0, 1.0, 1.0]) == [2, 2, 6, 6]
uneven = [0.0, 0.25, 1.5, 1.75, 2.0, 4.5, 4.5, 5.0, 7.25, 7.5, 8.0, 11.0, 11.125, 12.0]
add("positions_uneven", wavy, 5, "uneven positions with a tie, 3 passes, exact", pos=uneven)
add("positions_uneven_no_pass", wavy, 6, "uneven positions, even span, no pass, exact", 0,
    pos=uneven)
add("positions_degree2", wavy, 7, "uneven positions, degree 2, 2 passes, exact", 2, degree=2,
    pos=uneven)
add("positions_degree0", wavy, 4, "uneven positions, degree 0, 1 pass, exact", 1, degree=0,
    pos=uneven)
add("positions_outlier", ramp, 7, "an outlier at 7 is down-weighted, uneven positions, exact",
    pos=[j * 0.5 + (j % 4) * 0.125 for j in range(16)])
add("positions_clustered", [5.0, 7.0, 100.0], 3, "positions (0, 1e-200, 0.5): the line through two "
    "samples 1e-200 apart, whose offsets square to 0 in doubles: the samples back (ADR 0733)", 0,
    pos=[0.0, 1e-200, 0.5], tol={"abs": 0.0, "rel": 1e-14})
add("positions_clustered_degree2", [1.0, 2.0, 5.0, 10.0, 0.0], 4, "four positions 1e-200 apart "
    "and one at 1, degree 2, exact", 0, degree=2, pos=[0.0, 1e-200, 2e-200, 3e-200, 1.0],
    tol={"abs": 1e-13, "rel": 1e-12})
add("positions_across_the_doubles", [1.0, 2.0, 3.0, 4.0, 5.0], 4, "positions from -M to M: "
    "windows 1.5M wide, where the sliding rule meets a distance past M; a line, so the samples "
    "back (ADR 0733)",
    pos=[-big, -0.5 * big, 0.0, 0.5 * big, big], tol={"abs": 0.0, "rel": 1e-14})
add("positions_tiny", wavy[:10], 5, "uneven positions times 2^-1060, subnormal: exact as at "
    "scale 1 (powers of 2 there)", pos=[v * 2.0**-1060 for v in uneven[:10]])
add("positions_tied_pairs_passes", [-1.5, 1.5, 0.5, 1.75, -0.75, -3.0, -0.25], 7, "three tied "
    "groups of positions, 2 passes, degree 2: each window has three distinct positions, however "
    "many samples weigh", iterations=2, degree=2, pos=[0.0, 0.0, 0.25, 0.25, 0.75, 0.75, 0.75],
    tol={"abs": 1e-14, "rel": 1e-14})
add("positions_close_pair", [1.0, 2.0, 0.0, 5.0], 4, "degree 2, positions 0 and 1e-12: three "
    "distinct weighing positions, so the parabola interpolates and the fit is the samples "
    "(ADR 0735)", 0, degree=2, pos=[0.0, 1e-12, 0.5, 1.0], tol={"abs": 1e-15, "rel": 1e-15})
add("positions_slight_far_weight", [1.0, 3.0, 2.0, 0.0, 5.0, 4.0], 6, "at 1 the sample at 1e-9 "
    "weighs 2.7e-26 and the parabola interpolates: the fit is the mean at 1, 2 passes (ADR 0735)",
    2, degree=2, pos=[0.0, 0.0, 1e-9, 0.5, 1.0, 1.0], tol={"abs": 1e-15, "rel": 1e-15})
y = lowess([1.0, 2.0, 3.0, 0.0, 5.0], 5, 0, 1, pos=[0.0, 1e-200, 2e-200, 0.5, 1.0])
cases.append({"id": "lowess.positions_pivot_rounded_to_zero", "op": "lowess",
              "args": {"samples": [1.0, 2.0, 3.0, 0.0, 5.0], "span": 5, "iterations": 0,
                       "degree": 2, "positions": [0.0, 1e-200, 2e-200, 0.5, 1.0]},
              "expected": [float(v) for v in y], "tol": {"abs": 1e-15, "rel": 1e-15},
              "source": "exact generator at degree 1: four distinct weighing positions at 0, so no "
              "interpolation, and 1e-200 over 0.5 squares to 0, so the degree 2 pivot is 0 and the "
              "fit is the line (ADR 0733); the exact parabola gives the samples, so this pins a "
              "limitation, not the exact fit (ADR 0737)"})
for cid, gap in (("positions_close_triple", 1e-16), ("positions_closer_triple", 1e-100)):
    add(cid, [0.0, 1.0, 0.0, 0.0, 0.0], 5, f"four distinct weighing positions, three {gap:g} "
        "apart: a least squares parabola whose coefficients grow as 1/gap, which back-substitution "
        "with the constant column first cancelled (ADR 0737)", iterations=0, degree=2,
        pos=[-1.0, 0.0, gap, 2 * gap, 0.5], tol={"abs": 4e-16, "rel": 1e-15})
add("positions_degree0_fallback", [1.0, 20.0, 2.0, 1.0, 2.0], 4, "at 0 and 2 both samples weigh "
    "0 after the pass and only 4 weighs: one distinct position, not the sample's own, so the "
    "degree 0 fit there (ADR 0737)", iterations=1, degree=1, pos=[0, 2, 4, 6, 6])
add("positions_rank_deficient", [1.0, 1.0, -60.0, 20.0, 2.0, 1.0, 3.0], 7, "after the first pass "
    "the three at 5 weigh 0 and two distinct positions weigh: the line, degree 2 being singular "
    "(ADR 0737)", iterations=2, degree=2, pos=[1, 3, 5, 5, 5, 6, 6])
add("positions_none_weighs", [-1.0, 60.0, -2.0, -2.0, -1.0, 3.0], 4, "at 1 nothing weighs after "
    "the pass: the samples themselves (ADR 0737)", iterations=1, degree=0, pos=[1, 1, 2, 2, 3, 5])
add("positions_offset_underflows", [1.0, -1.0, 0.5, 0.25], 4, "at 0 and 5e-324 three distinct "
    "positions weigh, so the parabola interpolates and the fit is the sample, though 5e-324/8 "
    "underflows (ADR 0738)", iterations=0, degree=2, pos=[0, 5e-324, 4, 8], tol={"abs": 0.0, "rel": 1e-15})
add("positions_offset_underflows_line", [1.0, -1.0, 0.5, 0.25], 4, "the line at 0 and 5e-324: "
    "three distinct positions weigh, a least squares fit, whose exact value is the mean of the "
    "two (ADR 0738)", iterations=0, degree=1, pos=[0, 5e-324, 4, 8], tol={"abs": 1e-15, "rel": 1e-15})
add("positions_tie_and_underflow", [1.0, 3.0, -1.0, 0.5, 0.25], 5, "at 0 three distinct positions "
    "weigh in four rows: the parabola interpolates and the fit is the mean at 0 (ADR 0738)",
    iterations=0, degree=2, pos=[0, 0, 5e-324, 4, 8], tol={"abs": 0.0, "rel": 1e-15})
add("positions_weightless_first_of_a_tie", [0.0, 60.0, -3.0, 3.0, -2.0, -2.0], 6, "60 weighs 0 "
    "after a pass and the rest of the tie at 1 still counts: at 1e-323 the weighted mean of two "
    "positions (ADR 0738)", iterations=2, degree=0, pos=[1e-323, 1, 1, 1, 1, 3])
add("positions_subnormal_not_halved", [1.0, 2.0, 4.0, 8.0], 2, "span 2 at degree 0 on positions "
    "one subnormal apart: one position weighs, so each sample; halving would join 0 and 5e-324 "
    "(ADR 0733)", degree=0, pos=[0, 5e-324, 1e-323, 1.5e-323], tol={"abs": 0.0, "rel": 0.0})
add("positions_across_the_doubles_wide", [1.0, 4.0, 2.0, 5.0, 3.0], 5, "positions from -M to M "
    "in one window, whose width 2M is taken at half scale", iterations=0, pos=[-big, -0.5 * big, 0.0, 0.5 * big, big],
    tol={"abs": 0.0, "rel": 1e-14})
add("positions_weightless_far", [5.0, 7.0, 100.0], 3, "positions (0, 1e-300, 1e300): at the first "
    "two the far one weighs 0 and the line through them gives each sample; at the last only it "
    "weighs", iterations=0, pos=[0.0, 1e-300, 1e300], tol={"abs": 0.0, "rel": 1e-14})


def err(cid, why, **args):
    cases.append({"id": f"lowess.{cid}", "op": "lowess", "args": args,
                  "error": "invalid_argument", "source": why})


err("one_sample", "fewer than 2 samples", samples=[1.0], span=2)
err("empty", "no samples", samples=[], span=2)
err("span_one", "span below 2", samples=[1.0, 2.0, 3.0], span=1)
err("span_long", "span above N", samples=[1.0, 2.0, 3.0], span=4)
err("iterations_negative", "iterations below 0", samples=[1.0, 2.0, 3.0], span=2, iterations=-1)
err("nan", "a NaN sample", samples=[1.0, "nan", 3.0], span=2)
err("beyond_the_doubles", "the fit at 0 is 1.004 times the largest double (ADR 0729)",
    samples=[0.81 * big, 0.81 * big, -0.81 * big, 0.81e308], span=4, iterations=0)
err("just_past_the_rounding", "one sample below the largest double and six at it, span 6, "
    "degree 2, no pass: the exact fit at 2 is past it by 2.0e-14 of it, beyond the span's rounding "
    "2^-46 + 6 2^-52 = 1.55e-14, from the exact generator (ADR 0734)",
    samples=[1.7976931348618507e308] + [big] * 6, span=6, iterations=0, degree=2)
err("just_past_the_rounding_long", "199 samples at the largest double and the 101st lowered, "
    "span 200, degree 1, no pass: the exact line at the first is past it by 1.2e-13 of it, beyond "
    "the span's rounding 2^-46 + 200 2^-52 = 5.9e-14, from the exact generator (ADR 0734)",
    samples=[big] * 100 + [1.7976931347601287e308] + [big] * 99, span=200, iterations=0, degree=1)
err("degree_negative", "degree below 0", samples=[1.0, 2.0, 3.0], span=2, degree=-1)
err("degree_three", "degree above 2", samples=[1.0, 2.0, 3.0], span=2, degree=3)
err("positions_short", "fewer positions than samples", samples=[1.0, 2.0, 3.0], span=2,
    positions=[0.0, 1.0])
err("positions_decreasing", "positions not nondecreasing", samples=[1.0, 2.0, 3.0], span=2,
    positions=[0.0, 2.0, 1.0])
err("positions_nan", "a NaN position", samples=[1.0, 2.0, 3.0], span=2,
    positions=[0.0, "nan", 2.0])
err("positions_decreasing_first", "the first two positions decreasing",
    samples=[1.0, 2.0, 3.0], span=2, positions=[1.0, 0.0, 2.0])
err("positions_infinite", "an infinite position", samples=[1.0, 2.0, 3.0], span=2,
    positions=[0.0, 1.0, "inf"])
err("positions_minus_infinity_first", "minus infinity first: in order, but not finite",
    samples=[1.0, 2.0, 3.0], span=2, positions=["-inf", 0.0, 2.0])
err("positions_long", "more positions than samples", samples=[1.0, 2.0, 3.0], span=2,
    positions=[0.0, 1.0, 2.0, 3.0])
err("positions_none", "no positions for three samples", samples=[1.0, 2.0, 3.0], span=2,
    positions=[])
err("positions_decreasing_then_nan", "decreasing and then NaN: rejected either way",
    samples=[1.0, 2.0, 3.0], span=2, positions=[1.0, 0.0, "nan"])

check = "--check" in sys.argv[1:]
doc = {"schema": 1, "suite": "lowess",
       "description": "LOWESS (conventions: LOWESS; ADRs 0713, 0728, 0733).",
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
