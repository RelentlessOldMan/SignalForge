"""Writes vectors/cases/dwt.json, stdlib only.

Discrete wavelet transform, periodic, one level and multilevel (conventions: Discrete wavelet
transform; ADRs 0736, 0741 and 0756), and the stationary wavelet transform (ADR 0757). The
Haar and Daubechies 2 taps are formed from sqrt(2) and sqrt(3) in decimal at 40 digits; Daubechies 3 to 10 from the spectral factorization of
cos^2N(w/2) P(sin^2(w/2)), P(y) = sum_k<N C(N-1+k, k) y^k, its zeros inside the unit circle, at
80 digits (ADR 0756). The sums a_k = sum h_j x[(2k + j) mod N] and d_k = sum g_j x[(2k + j) mod N],
g_j = (-1)^j h_{L-1-j}, taken at that precision, and the inverse likewise from
x[(2k + j) mod N] += h_j a_k + g_j d_k, then rounded once to doubles. Multilevel cases carry
the exact sums from level to level and round once at the end, subnormal ones too (ADR 0743).

Run from the repo root: python vectors/generators/dwt.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import pathlib
import sys
from decimal import Decimal, getcontext, localcontext
from math import comb

getcontext().prec = 40
S2, S3 = Decimal(2).sqrt(), Decimal(3).sqrt()


def cmul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def cdiv(a, b):
    m = b[0] * b[0] + b[1] * b[1]
    return ((a[0] * b[0] + a[1] * b[1]) / m, (a[1] * b[0] - a[0] * b[1]) / m)


def csqrt(a):
    r = (a[0] * a[0] + a[1] * a[1]).sqrt()
    im = ((r - a[0]) / 2).sqrt()
    return (((r + a[0]) / 2).sqrt(), -im if a[1] < 0 else im)


def poly_roots(coef):
    # Durand-Kerner on the polynomial with ascending coefficients coef (complex pairs)
    n = len(coef) - 1
    a = [cdiv(c, coef[-1]) for c in coef]
    z, p = [], (Decimal(1), Decimal(0))
    for _ in range(n):
        z.append(p)
        p = cmul(p, (Decimal("0.4"), Decimal("0.9")))
    for _ in range(500):
        new, big = [], Decimal(0)
        for i in range(n):
            v = a[n]
            for c in reversed(a[:n]):
                v = cmul(v, z[i])
                v = (v[0] + c[0], v[1] + c[1])
            den = (Decimal(1), Decimal(0))
            for j in range(n):
                if j != i:
                    den = cmul(den, (z[i][0] - z[j][0], z[i][1] - z[j][1]))
            s = cdiv(v, den)
            new.append((z[i][0] - s[0], z[i][1] - s[1]))
            big = max(big, abs(s[0]) + abs(s[1]))
        z = new
        if big < Decimal(10) ** -70:
            return z
    raise AssertionError("no convergence")


def daubechies(n):
    # h_k the coefficient of w^(2n-1-k) in (w + 1)^n prod (w - z_i), z_i the zeros inside the
    # unit circle of z^2 - (2 - 4 y_i) z + 1 for each root y_i of P, scaled to sum sqrt(2)
    with localcontext() as ctx:
        ctx.prec = 80
        one, zero = Decimal(1), Decimal(0)
        ys = poly_roots([(Decimal(comb(n - 1 + k, k)), zero) for k in range(n)])
        zs = []
        for y in ys:
            b = (one - 2 * y[0], -2 * y[1])
            s = csqrt((b[0] * b[0] - b[1] * b[1] - one, 2 * b[0] * b[1]))
            z1, z2 = (b[0] + s[0], b[1] + s[1]), (b[0] - s[0], b[1] - s[1])
            zs.append(z1 if z1[0] ** 2 + z1[1] ** 2 < one else z2)
        poly = [(one, zero)]
        for r in [(-one, zero)] * n + zs:
            nxt = poly + [(zero, zero)]
            for k, c in enumerate(poly):
                m = cmul(c, r)
                nxt[k + 1] = (nxt[k + 1][0] - m[0], nxt[k + 1][1] - m[1])
            poly = nxt
        assert max(abs(c[1]) for c in poly) < Decimal(10) ** -60
        total = sum(c[0] for c in poly)
        h = [c[0] * Decimal(2).sqrt() / total for c in poly]
    return [+v for v in h]  # rounded to 40 digits


TAPS = {
    "haar": [1 / S2, 1 / S2],
    "db2": [
        (1 + S3) / (4 * S2),
        (3 + S3) / (4 * S2),
        (3 - S3) / (4 * S2),
        (1 - S3) / (4 * S2),
    ],
}
for _n in range(3, 11):
    TAPS[f"db{_n}"] = daubechies(_n)
assert (
    TAPS["db2"] == [+v for v in daubechies(2)]
    or max(abs(u - v) for u, v in zip(TAPS["db2"], daubechies(2), strict=True))
    < Decimal(10) ** -38
)
TOL = {"abs": 1e-15, "rel": 1e-15}
cases = []


def filters(wavelet):
    h = TAPS[wavelet]
    return h, [h[-1 - j] if j % 2 == 0 else -h[-1 - j] for j in range(len(h))]


def forward_exact(xs, wavelet):
    h, g = filters(wavelet)
    n = len(xs)
    a = [sum(h[j] * xs[(2 * k + j) % n] for j in range(len(h))) for k in range(n // 2)]
    d = [sum(g[j] * xs[(2 * k + j) % n] for j in range(len(h))) for k in range(n // 2)]
    return a, d


def inverse_exact(a, d, wavelet):
    h, g = filters(wavelet)
    n = 2 * len(a)
    y = [Decimal(0)] * n
    for k in range(len(a)):
        for j in range(len(h)):
            y[(2 * k + j) % n] += h[j] * a[k] + g[j] * d[k]
    return y


def forward(x, wavelet):
    a, d = forward_exact([Decimal(v) for v in x], wavelet)
    return [float(v) for v in a], [float(v) for v in d]


def inverse(a, d, wavelet):
    y = inverse_exact([Decimal(v) for v in a], [Decimal(v) for v in d], wavelet)
    return [float(v) for v in y]


def enc(v):
    # a double past the largest is written as the vectors' "inf"
    return v if abs(v) != float("inf") else ("inf" if v > 0 else "-inf")


def add(cid, x, wavelet, why, tol=TOL):
    a, d = forward(x, wavelet)
    cases.append(
        {
            "id": f"dwt.{cid}",
            "op": "dwt",
            "args": {"samples": x, "wavelet": wavelet},
            "expected": {
                "approximation": [enc(v) for v in a],
                "detail": [enc(v) for v in d],
            },
            "tol": tol,
            "source": why,
        }
    )


def add_inverse(cid, a, d, wavelet, why, tol=TOL):
    cases.append(
        {
            "id": f"dwt.{cid}",
            "op": "idwt",
            "args": {"approximation": a, "detail": d, "wavelet": wavelet},
            "expected": inverse(a, d, wavelet),
            "tol": tol,
            "source": why,
        }
    )


X = [0.3, -0.7, 1.1, 0.4, -0.9, 0.2, 0.8, -0.6, 0.5, 1.3, -0.1, 0.05]
BIG = 1.7976931348623157e308
add(
    "haar_hand",
    [1.0, 2.0, 3.0, 5.0],
    "haar",
    "Haar: (x0 + x1)/sqrt2, (x0 - x1)/sqrt2, small enough to check by hand; "
    "decimal at 40 digits",
)
add("haar", X, "haar", "Haar, 12 samples, decimal at 40 digits")
add(
    "db2",
    X,
    "db2",
    "Daubechies 2, 12 samples, decimal at 40 digits; the last pair wraps",
)
add(
    "db2_impulse",
    [1.0] + [0.0] * 7,
    "db2",
    "Daubechies 2 of an impulse: the taps, h0 and h2 at k = 0 and 3 (the wrap)",
)
add(
    "db2_two",
    [0.6, -1.7],
    "db2",
    "Daubechies 2 on two samples, the filter wrapping twice",
)
add(
    "db2_line",
    [0.25 * i - 1.0 for i in range(16)],
    "db2",
    "Daubechies 2 of a line: detail 0 but where the filter wraps (two vanishing moments)",
)
XBIG = [BIG, 0.75 * BIG, -BIG, -0.5 * BIG]
add(
    "db2_partial_overflow",
    XBIG,
    "db2",
    "Daubechies 2 at the largest double: partial sums reach 1.13 BIG, every result fits",
    {"abs": 0.0, "rel": 1e-15},
)
add(
    "db2_tiny",
    [5e-324, -1.5e-323, 2.5e-323, 1e-323],
    "db2",
    "Daubechies 2 of subnormals: scaled up, each sum is rounded once to a subnormal, so exactly "
    "the rounded decimal sum",
    {"abs": 0.0, "rel": 0.0},
)
add(
    "haar_wide_range",
    [1e308, 1e308, 1e-300, 1e-300],
    "haar",
    "Haar of samples 1e308 and 1e-300: a_1 = 1.41e-300 is far above the subnormals and must not "
    "be lost to the large samples' scale (review of ADR 0736); decimal at 40 digits",
    {"abs": 0.0, "rel": 1e-15},
)
add(
    "db2_wide_range",
    [1e300, 0.0, 1e-20, 3e-20, -2e-20, 5e-21],
    "db2",
    "Daubechies 2 with one sample 1e300 and the rest near 1e-20: each sum keeps its own digits; "
    "decimal at 40 digits",
    {"abs": 0.0, "rel": 1e-15},
)
add_inverse(
    "haar_inverse",
    [3.0, -1.0],
    [1.0, 2.0],
    "haar",
    "Haar inverse by hand: x_2k = (a_k + d_k)/sqrt2, x_2k+1 = (a_k - d_k)/sqrt2",
)
add_inverse(
    "db2_inverse", X[:6], X[6:], "db2", "Daubechies 2 inverse, decimal at 40 digits"
)
add_inverse(
    "db2_inverse_one",
    [0.6],
    [-1.7],
    "db2",
    "Daubechies 2 inverse of one pair, the filter wrapping twice",
)
add_inverse(
    "db2_inverse_big",
    *forward(XBIG, "db2"),
    "db2",
    "Daubechies 2 inverse of db2_partial_overflow's coefficients, back to its samples "
    "near the largest double; every partial sum fits",
    {"abs": 0.0, "rel": 1e-15},
)
add_inverse(
    "haar_inverse_wide_range",
    [1e308, 1e-300],
    [0.0, 2e-300],
    "haar",
    "Haar inverse with coefficients 1e308 and 1e-300: the small samples come back "
    "(review of ADR 0736); decimal at 40 digits",
    {"abs": 0.0, "rel": 1e-15},
)
add_inverse(
    "db2_inverse_overflow",
    [BIG, -0.5 * BIG],
    [BIG, -0.5 * BIG],
    "db2",
    "Daubechies 2 inverse at the largest double: h0 a0 + g0 d0 is 1.27 BIG, past the "
    "doubles, and the result fits (0.92 BIG); decimal at 40 digits",
    {"abs": 0.0, "rel": 1e-15},
)

X16 = X + [0.7, -0.4, 0.9, -1.2]

# Daubechies 3 to 10 (ADR 0756)
for _n in range(3, 11):
    w = f"db{_n}"
    add(
        f"{w}_impulse",
        [1.0] + [0.0] * (2 * _n - 1),
        w,
        f"Daubechies {_n} of an impulse, {2 * _n} samples: the even taps h_(-2k mod L) and the "
        "detail g_(-2k mod L) = h_(odd), each a single product, so the nearest doubles of the "
        "taps from the spectral factorization at 80 digits",
        {"abs": 0.0, "rel": 0.0},
    )
    add(
        w,
        X,
        w,
        f"Daubechies {_n}, 12 samples, {2 * _n} taps wrapping; decimal at 40 digits",
    )
    add_inverse(
        f"{w}_inverse",
        X[:6],
        X[6:],
        w,
        f"Daubechies {_n} inverse, decimal at 40 digits",
    )
add(
    "db4_cubic",
    [((i - 16) / 16) ** 3 - 0.5 * ((i - 16) / 16) for i in range(32)],
    "db4",
    "Daubechies 4 of a cubic: detail 0 but where the filter wraps (four vanishing moments); "
    "decimal at 40 digits",
)
add(
    "db10_degree9",
    [((i - 24) / 24) ** 9 + 0.3 * ((i - 24) / 24) ** 4 for i in range(48)],
    "db10",
    "Daubechies 10 of a polynomial of degree 9: detail 0 but where the filter wraps (ten "
    "vanishing moments); decimal at 40 digits",
    {"abs": 1e-15, "rel": 1e-14},
)
XB10 = [BIG if v >= 0 else -BIG for v in [float(h) for h in TAPS["db10"]]]
add(
    "db10_past_the_doubles",
    XB10 + [0.0] * 4,
    "db10",
    "Daubechies 10 of the largest double with each tap's sign: a_0 = 2.53 BIG is past the "
    "doubles, its partial sums past them too before the end; the other coefficients fit "
    "(ADR 0756); decimal at 40 digits",
    {"abs": 0.0, "rel": 1e-15},
)
XB6 = [
    0.3 * BIG * v for v in (1, -0.75, 0.5, 1, -1, 0.25, 0.4, -0.5, 0.9, -0.3, 0.6, -1)
]
add_inverse(
    "db6_inverse_big",
    *forward(XB6, "db6"),
    "db6",
    "Daubechies 6 inverse of coefficients from samples up to 0.3 BIG, back to them; "
    "decimal at 40 digits",
    {"abs": 0.0, "rel": 1e-15},
)
add(
    "db8_tiny",
    [5e-324, -1.5e-323, 2.5e-323, 1e-323, 0.0, 3e-323, -5e-324, 2e-323],
    "db8",
    "Daubechies 8 of subnormals: scaled up, each sum rounded once to a subnormal",
    {"abs": 0.0, "rel": 0.0},
)


TINY = Decimal(2) ** -1074


def no_ties(values):
    # a subnormal result rounds once onto multiples of 2^-1074: none may be near a tie, so the
    # code's rounding of its scaled levels cannot flip it (ADR 0743)
    for v in values:
        if abs(v) < 2 * Decimal(2) ** -1022:
            f = abs(v) / TINY % 1
            assert abs(f - Decimal("0.5")) > Decimal("1e-6"), v


def add_multi(cid, x, wavelet, levels, why, tol=TOL):
    # each level transforms the last level's exact approximation; rounded once at the end
    a, ds = [Decimal(v) for v in x], []
    for _ in range(levels):
        a, d = forward_exact(a, wavelet)
        ds.insert(0, d)
    no_ties([v for c in [a] + ds for v in c])
    out = [[enc(float(v)) for v in c] for c in [a] + ds]
    cases.append(
        {
            "id": f"dwt.{cid}",
            "op": "dwt_multilevel",
            "args": {"samples": x, "wavelet": wavelet, "levels": levels},
            "expected": out,
            "tol": tol,
            "source": why,
        }
    )


def add_multi_inverse(cid, coefficients, wavelet, why, tol=TOL):
    a = [Decimal(v) for v in coefficients[0]]
    for d in coefficients[1:]:
        a = inverse_exact(a, [Decimal(v) for v in d], wavelet)
    no_ties(a)
    cases.append(
        {
            "id": f"dwt.{cid}",
            "op": "idwt_multilevel",
            "args": {"coefficients": coefficients, "wavelet": wavelet},
            "expected": [enc(float(v)) for v in a],
            "tol": tol,
            "source": why,
        }
    )


add_multi(
    "multilevel_haar",
    X16,
    "haar",
    2,
    "Haar, two levels of 16 samples (ADR 0741): exact sums carried level to level, "
    "decimal at 40 digits",
)
add_multi(
    "multilevel_db2",
    X16,
    "db2",
    3,
    "Daubechies 2, three levels of 16 samples, the last on 4 approximations wrapping; "
    "decimal at 40 digits",
)
add_multi(
    "multilevel_db2_full",
    X[:8],
    "db2",
    3,
    "Daubechies 2, three levels of 8 samples down to one approximation, the last level "
    "wrapping twice; decimal at 40 digits",
)
add_multi(
    "multilevel_one_level",
    X,
    "db2",
    1,
    "One level is dwt: [a_1, d_1] of dwt.db2's samples; decimal at 40 digits",
)
add_multi(
    "multilevel_haar_constant",
    [2.0] * 8,
    "haar",
    3,
    "Haar of a constant 2, three levels: a_3 = 2 * 8 / sqrt8 = 4 sqrt2, every detail 0",
)
add_multi(
    "multilevel_last_level_overflow",
    [0.6 * BIG] * 4,
    "haar",
    2,
    "Haar of 0.6 BIG, two levels: a_1 = 0.85 BIG fits, a_2 = 1.2 BIG is past the doubles, "
    "as one dwt gives it",
    {"abs": 0.0, "rel": 1e-15},
)
add_multi(
    "multilevel_db7",
    X16,
    "db7",
    2,
    "Daubechies 7, two levels of 16 samples, 14 taps on 8 approximations wrapping; "
    "decimal at 40 digits (ADR 0756)",
)
add_multi_inverse(
    "multilevel_inverse_db9",
    [X16[:4], X16[4:8], X16[8:]],
    "db9",
    "Daubechies 9 inverse of two levels; decimal at 40 digits (ADR 0756)",
)
add_multi_inverse(
    "multilevel_inverse_db2",
    [X16[:2], X16[2:4], X16[4:8], X16[8:]],
    "db2",
    "Daubechies 2 inverse of three levels: exact sums carried level to level, "
    "decimal at 40 digits",
)
add_multi_inverse(
    "multilevel_inverse_haar",
    [[3.0], [-1.0], [1.0, 2.0]],
    "haar",
    "Haar inverse of two levels: a_1 = (sqrt2, 2 sqrt2), then x by hand from "
    "a_1 and d_1; decimal at 40 digits",
)
add_multi_inverse(
    "multilevel_inverse_one_pair",
    [X[:6], X[6:]],
    "db2",
    "One pair is idwt: dwt.db2_inverse's samples; decimal at 40 digits",
)
add_multi_inverse(
    "multilevel_inverse_last_level_overflow",
    [[BIG], [BIG]],
    "haar",
    "Haar inverse of (BIG, BIG): x_0 = sqrt2 BIG is past the doubles, as one idwt "
    "gives it, and x_1 = 0",
    {"abs": 0.0, "rel": 1e-15},
)

SUB = [
    k * 5e-324 for k in (7, 3, -5, 11, 2, -8, 4, 6)
]  # haar level 2 sums even, no ties
add_multi(
    "multilevel_subnormal_haar",
    SUB,
    "haar",
    3,
    "Haar, three levels of subnormal samples (multiples of 2^-1074): each coefficient the "
    "exact transform rounded once to the subnormals, not level by level (ADR 0743); "
    "decimal at 40 digits",
    {"abs": 0.0, "rel": 1e-15},
)
add_multi(
    "multilevel_subnormal_db2",
    SUB,
    "db2",
    2,
    "Daubechies 2, two levels of subnormal samples, rounded once (ADR 0743); decimal at 40 "
    "digits",
    {"abs": 0.0, "rel": 1e-15},
)
add_multi_inverse(
    "multilevel_inverse_subnormal",
    [SUB[:1], SUB[1:2], SUB[2:4], SUB[4:]],
    "db2",
    "Daubechies 2 inverse of three levels of subnormal coefficients, each "
    "sample rounded once (ADR 0743); decimal at 40 digits",
    {"abs": 0.0, "rel": 1e-15},
)


# Stationary wavelet transform (ADR 0757): level l at step s = 2^(l-1),
# a_l[k] = sum h_j a_(l-1)[(k + s j) mod N], d_l likewise with g; the inverse
# a_(l-1)[i] = sum (h_j/2) a_l[(i - s j) mod N] + (g_j/2) d_l[(i - s j) mod N]; exact sums carried
# from level to level and rounded once
def swt_exact(xs, wavelet, levels):
    h, g = filters(wavelet)
    n, a, ds = len(xs), xs, []
    for level in range(levels):
        s = 1 << level
        a, d = (
            [sum(f[j] * a[(k + s * j) % n] for j in range(len(h))) for k in range(n)]
            for f in (h, g)
        )
        ds.insert(0, d)
    return [a] + ds


def iswt_exact(c, wavelet):
    h, g = filters(wavelet)
    n, a = len(c[0]), c[0]
    levels = len(c) - 1
    for i, d in enumerate(c[1:]):
        s = 1 << (levels - 1 - i)
        a = [
            sum(
                h[j] / 2 * a[(k - s * j) % n] + g[j] / 2 * d[(k - s * j) % n]
                for j in range(len(h))
            )
            for k in range(n)
        ]
    return a


def add_swt(cid, x, wavelet, levels, why, tol=TOL):
    c = swt_exact([Decimal(v) for v in x], wavelet, levels)
    no_ties([v for arr in c for v in arr])
    cases.append(
        {
            "id": f"dwt.{cid}",
            "op": "swt",
            "args": {"samples": x, "wavelet": wavelet, "levels": levels},
            "expected": [[enc(float(v)) for v in arr] for arr in c],
            "tol": tol,
            "source": why,
        }
    )


def add_iswt(cid, coefficients, wavelet, why, tol=TOL):
    a = iswt_exact([[Decimal(v) for v in arr] for arr in coefficients], wavelet)
    no_ties(a)
    cases.append(
        {
            "id": f"dwt.{cid}",
            "op": "iswt",
            "args": {"coefficients": coefficients, "wavelet": wavelet},
            "expected": [enc(float(v)) for v in a],
            "tol": tol,
            "source": why,
        }
    )


add_swt(
    "swt_haar_hand",
    [1.0, 2.0, 3.0, 5.0],
    "haar",
    1,
    "Haar, one level: a_k = (x_k + x_(k+1))/sqrt2, d_k = (x_k - x_(k+1))/sqrt2, x_4 = x_0; "
    "small enough to check by hand",
)
add_swt(
    "swt_db2",
    X,
    "db2",
    2,
    "Daubechies 2, two levels of 12 samples, the second at step 2; "
    "decimal at 40 digits",
)
add_swt(
    "swt_db4",
    X16,
    "db4",
    3,
    "Daubechies 4, three levels of 16 samples, the last at step 4 "
    "with 8 taps wrapping twice; decimal at 40 digits",
)
add_swt(
    "swt_db7",
    X16,
    "db7",
    4,
    "Daubechies 7, four levels of 16 samples, the last at step 8 "
    "with 14 taps; decimal at 40 digits",
)
add_swt(
    "swt_db10",
    X16,
    "db10",
    2,
    "Daubechies 10, two levels of 16 samples; decimal at 40 digits",
)
add_swt(
    "swt_haar_constant",
    [2.0] * 8,
    "haar",
    3,
    "Haar of a constant 2, three levels: a_3 = 2 sqrt2^3 = 4 sqrt2, every detail 0",
)
add_swt(
    "swt_subnormal",
    SUB,
    "db2",
    2,
    "Daubechies 2, two levels of subnormal samples: each coefficient the exact transform "
    "rounded once (as ADR 0743); decimal at 40 digits",
    {"abs": 0.0, "rel": 1e-15},
)
add_swt(
    "swt_last_level_overflow",
    [0.6 * BIG] * 4,
    "haar",
    2,
    "Haar of 0.6 BIG, two levels: a_1 = 0.85 BIG fits, a_2 = 1.2 BIG is past the doubles",
    {"abs": 0.0, "rel": 1e-15},
)
add_swt(
    "swt_db10_near_the_largest",
    [0.3 * BIG * v for v in X16],
    "db10",
    1,
    "Daubechies 10 of samples up to 0.39 BIG, one level: every coefficient fits; decimal at "
    "40 digits; abs 1e293, about 4 ulps of sum|h| max|x|, for the coefficients that cancel",
    {"abs": 1e293, "rel": 1e-15},
)
add_iswt(
    "iswt_haar_hand",
    [[3.0, 1.0], [1.0, -1.0]],
    "haar",
    "Haar inverse, one level: x_i = (a_i + d_i + a_(i-1) - d_(i-1))/(2 sqrt2), by hand",
)
add_iswt(
    "iswt_db3",
    [X16[:8], X16[8:], X[:8]],
    "db3",
    "Daubechies 3 inverse of two levels of 8, the first at step 2; decimal at 40 digits",
)
add_iswt(
    "iswt_db10",
    [
        [float(v) for v in arr]
        for arr in swt_exact([Decimal(v) for v in X16], "db10", 2)
    ],
    "db10",
    "Daubechies 10 inverse of swt_db10's coefficients, back to its samples to rounding; "
    "decimal at 40 digits",
)
add_iswt(
    "iswt_subnormal",
    [SUB[:4], SUB[4:]],
    "db2",
    "Daubechies 2 inverse of subnormal coefficients, each sample rounded once; decimal at "
    "40 digits",
    {"abs": 0.0, "rel": 1e-15},
)
add_iswt(
    "iswt_last_level_overflow",
    [[BIG, BIG], [BIG, -BIG]],
    "haar",
    "Haar inverse at the largest double: x_0 = 4 BIG/(2 sqrt2) = sqrt2 BIG is past the "
    "doubles, x_1 = 0",
    {"abs": 0.0, "rel": 1e-15},
)


# Wavelet packet transform (ADR 0759): every node split by the one-level transform, natural order
# (a node's bits from the top its path, 0 approximation, 1 detail) or frequency order (position p
# holds natural node p XOR (p >> 1)); exact sums carried from level to level and rounded once
def gray(p):
    return p ^ (p >> 1)


def wpt_exact(xs, wavelet, levels, order):
    nodes = [xs]
    for _ in range(levels):
        nodes = [part for v in nodes for part in forward_exact(v, wavelet)]
    return (
        [nodes[gray(p)] for p in range(len(nodes))] if order == "frequency" else nodes
    )


def iwpt_exact(c, wavelet, order):
    nodes = list(c)
    if order == "frequency":
        for p, v in enumerate(c):
            nodes[gray(p)] = v
    while len(nodes) > 1:
        nodes = [
            inverse_exact(nodes[i], nodes[i + 1], wavelet)
            for i in range(0, len(nodes), 2)
        ]
    return nodes[0]


def add_wpt(cid, x, wavelet, levels, why, order=None, tol=TOL):
    c = wpt_exact([Decimal(v) for v in x], wavelet, levels, order or "natural")
    no_ties([v for arr in c for v in arr])
    args = {"samples": x, "wavelet": wavelet, "levels": levels}
    if order is not None:
        args["order"] = order
    cases.append(
        {
            "id": f"dwt.{cid}",
            "op": "wpt",
            "args": args,
            "expected": [[enc(float(v)) for v in arr] for arr in c],
            "tol": tol,
            "source": why,
        }
    )


def add_iwpt(cid, coefficients, wavelet, why, order=None, tol=TOL):
    a = iwpt_exact(
        [[Decimal(v) for v in arr] for arr in coefficients], wavelet, order or "natural"
    )
    no_ties(a)
    args = {"coefficients": coefficients, "wavelet": wavelet}
    if order is not None:
        args["order"] = order
    cases.append(
        {
            "id": f"dwt.{cid}",
            "op": "iwpt",
            "args": args,
            "expected": [enc(float(v)) for v in a],
            "tol": tol,
            "source": why,
        }
    )


add_wpt(
    "wpt_haar_hand",
    [1.0, 2.0, 3.0, 5.0],
    "haar",
    2,
    "Haar, two levels: a = (3, 8)/sqrt2, d = (-1, -2)/sqrt2, then each split again: "
    "aa 11/2, ad -5/2, da -3/2, dd 1/2 in natural order, by hand",
)
add_wpt(
    "wpt_haar_hand_frequency",
    [1.0, 2.0, 3.0, 5.0],
    "haar",
    2,
    "wpt_haar_hand in frequency order: positions 0 to 3 hold natural nodes 0, 1, 3, 2 "
    "(p XOR p >> 1), so aa, ad, dd, da",
    "frequency",
)
add_wpt(
    "wpt_haar_hand_natural",
    [1.0, 2.0, 3.0, 5.0],
    "haar",
    2,
    "wpt_haar_hand with order natural given",
    "natural",
)
add_wpt(
    "wpt_db2",
    X,
    "db2",
    2,
    "Daubechies 2, two levels of 12 samples: both level-1 nodes "
    "split, four nodes of 3; decimal at 40 digits",
)
add_wpt(
    "wpt_db4_frequency",
    X16,
    "db4",
    3,
    "Daubechies 4, three levels of 16 samples, eight nodes of 2 in frequency order "
    "(natural 0, 1, 3, 2, 6, 7, 5, 4); decimal at 40 digits",
    "frequency",
)
add_wpt(
    "wpt_db7",
    X16,
    "db7",
    2,
    "Daubechies 7, two levels of 16 samples, 14 taps wrapping "
    "on nodes of 8; decimal at 40 digits",
)
add_wpt(
    "wpt_db10_frequency",
    X16,
    "db10",
    2,
    "Daubechies 10, two levels of 16 samples in frequency order; decimal at 40 digits",
    "frequency",
)
add_wpt(
    "wpt_haar_constant",
    [2.0] * 8,
    "haar",
    3,
    "Haar of a constant 2, three levels: the all-approximation node 2 sqrt2^3 = 4 sqrt2, "
    "every other node 0",
)
add_wpt(
    "wpt_subnormal",
    SUB,
    "db2",
    2,
    "Daubechies 2, two levels of subnormal samples: each coefficient the exact transform "
    "rounded once (as ADR 0743); decimal at 40 digits",
    tol={"abs": 0.0, "rel": 1e-15},
)
add_wpt(
    "wpt_last_level_overflow",
    [0.6 * BIG] * 4,
    "haar",
    2,
    "Haar of 0.6 BIG, two levels: a = 0.85 BIG fits, aa = 1.2 BIG is past the doubles, "
    "the other nodes 0",
    tol={"abs": 0.0, "rel": 1e-15},
)
add_iwpt(
    "iwpt_haar_hand",
    [[5.5], [-2.5], [-1.5], [0.5]],
    "haar",
    "Haar inverse of wpt_haar_hand's nodes: back to 1, 2, 3, 5, by hand",
)
add_iwpt(
    "iwpt_haar_hand_frequency",
    [[5.5], [-2.5], [0.5], [-1.5]],
    "haar",
    "Haar inverse of wpt_haar_hand_frequency's nodes: back to 1, 2, 3, 5",
    "frequency",
)
add_iwpt(
    "iwpt_db3_frequency",
    [X16[:4], X16[4:8], X16[8:12], X16[12:]],
    "db3",
    "Daubechies 3 inverse of four nodes of 4 in frequency order; decimal at 40 digits",
    "frequency",
)
add_iwpt(
    "iwpt_db5",
    [X[:3], X[3:6], X[6:9], X[9:]],
    "db5",
    "Daubechies 5 inverse of four nodes of 3, 10 taps wrapping on 3 and 6; decimal at 40 "
    "digits",
)
add_iwpt(
    "iwpt_db10",
    [
        [float(v) for v in arr]
        for arr in wpt_exact([Decimal(v) for v in X16], "db10", 2, "natural")
    ],
    "db10",
    "Daubechies 10 inverse of the natural-order nodes of wpt_db10_frequency's samples, back "
    "to them to rounding; decimal at 40 digits",
)
add_iwpt(
    "iwpt_subnormal",
    [SUB[:2], SUB[2:4], SUB[4:6], SUB[6:]],
    "db2",
    "Daubechies 2 inverse of subnormal nodes, each sample rounded once; decimal at 40 "
    "digits",
    tol={"abs": 0.0, "rel": 1e-15},
)
add_iwpt(
    "iwpt_last_level_overflow",
    [[BIG], [BIG]],
    "haar",
    "Haar inverse of (BIG, BIG): x_0 = sqrt2 BIG is past the doubles, x_1 = 0",
    tol={"abs": 0.0, "rel": 1e-15},
)


# Two-dimensional transform (ADR 0760): the one-level transform along each row, then down each
# column; exact sums, the order of the axes immaterial, rounded once
def dwt2_exact(xs, wavelet):
    def cols(m):
        return [list(c) for c in zip(*m)]

    lo, hi = [], []
    for row in xs:
        a, d = forward_exact(row, wavelet)
        lo.append(a)
        hi.append(d)
    parts = []
    for m in (lo, hi):
        ac, dc = zip(*(forward_exact(c, wavelet) for c in cols(m)))
        parts.append((cols(ac), cols(dc)))
    (aa, ha), (av, hd) = parts
    return aa, ha, av, hd


def idwt2_exact(aa, ha, av, hd, wavelet):
    def cols(m):
        return [list(c) for c in zip(*m)]

    lo = cols([inverse_exact(a, d, wavelet) for a, d in zip(cols(aa), cols(ha))])
    hi = cols([inverse_exact(a, d, wavelet) for a, d in zip(cols(av), cols(hd))])
    return [inverse_exact(a, d, wavelet) for a, d in zip(lo, hi)]


def matrix(m):
    return [[enc(float(v)) for v in row] for row in m]


def add_dwt2(cid, x, wavelet, why, tol=TOL):
    aa, ha, av, hd = dwt2_exact([[Decimal(v) for v in row] for row in x], wavelet)
    no_ties([v for m in (aa, ha, av, hd) for row in m for v in row])
    cases.append(
        {
            "id": f"dwt.{cid}",
            "op": "dwt2",
            "args": {"samples": x, "wavelet": wavelet},
            "expected": {
                "approximation": matrix(aa),
                "horizontal": matrix(ha),
                "vertical": matrix(av),
                "diagonal": matrix(hd),
            },
            "tol": tol,
            "source": why,
        }
    )


def add_idwt2(cid, aa, ha, av, hd, wavelet, why, tol=TOL):
    y = idwt2_exact(
        *([[Decimal(v) for v in row] for row in m] for m in (aa, ha, av, hd)), wavelet
    )
    no_ties([v for row in y for v in row])
    cases.append(
        {
            "id": f"dwt.{cid}",
            "op": "idwt2",
            "args": {
                "approximation": aa,
                "horizontal": ha,
                "vertical": av,
                "diagonal": hd,
                "wavelet": wavelet,
            },
            "expected": matrix(y),
            "tol": tol,
            "source": why,
        }
    )


M4 = [X[0:4], X[4:8], X[8:12], X16[12:16]]
M6x8 = [
    [round(0.37 * ((3 * r + 5 * c) % 11) - 1.1 + 0.013 * r * c, 6) for c in range(8)]
    for r in range(6)
]
SUB2 = [
    [k * 5e-324 for k in row]
    for row in ((7, 3, -5, 11), (2, -8, 4, 6), (9, -1, 5, 3), (-4, 10, 1, -7))
]
add_dwt2(
    "dwt2_haar_hand",
    [[1.0, 2.0], [3.0, 5.0]],
    "haar",
    "Haar of [[a, b], [c, d]]: (a + b + c + d)/2, horizontal (a + b - c - d)/2, vertical "
    "(a - b + c - d)/2, diagonal (a - b - c + d)/2: 5.5, -2.5, -1.5, 0.5 by hand",
)
add_dwt2(
    "dwt2_haar_2x4",
    [[1.0, 2.0, 3.0, 5.0], [-2.0, 0.5, 4.0, 1.0]],
    "haar",
    "Haar, 2 rows of 4: each 2 by 2 block by hand as above",
)
add_dwt2("dwt2_db2", M4, "db2", "Daubechies 2 of 4 by 4, the taps wrapping both ways")
add_dwt2(
    "dwt2_db4_6x8",
    M6x8,
    "db4",
    "Daubechies 4 of 6 rows by 8 columns: 8 taps wrap the 6 rows more than once",
)
add_dwt2(
    "dwt2_db10",
    M4,
    "db10",
    "Daubechies 10 of 4 by 4: 20 taps wrap many times each way",
    {"abs": 2e-15, "rel": 2e-15},
)
add_dwt2(
    "dwt2_subnormal",
    SUB2,
    "db2",
    "Daubechies 2 of subnormals: scaled up, each sum rounded once to a subnormal",
    {"abs": 0.0, "rel": 0.0},
)
add_dwt2(
    "dwt2_near_largest",
    [[0.4 * BIG] * 2] * 2,
    "haar",
    "Haar of a constant 0.4 times the largest double: approximation 0.8 times it, finite, "
    "the others 0; scaled down before the first pass",
)
add_dwt2(
    "dwt2_overflow",
    [[0.6 * BIG] * 2] * 2,
    "haar",
    "Haar of a constant 0.6 times the largest double: approximation 1.2 times it, past the "
    "doubles, inf; the others 0",
)
H10 = [1 if v > 0 else -1 for v in filters("db10")[0]]
PEAK = [s if j < 5 else -s for j, s in enumerate(H10)]
T21 = 0.99 * 2.0**1022
PEAK_X = [[T21 * pr * q for q in H10] for pr in PEAK]
for row in dwt2_exact([[Decimal(v) for v in r] for r in PEAK_X], "db10"):
    for m in row:
        for v in m:
            assert abs(abs(v) / Decimal(BIG) - 1) > Decimal("1e-10"), v
add_dwt2(
    "dwt2_partial_sums_near_largest",
    PEAK_X,
    "db10",
    "Daubechies 10 of t p q^T, t = 0.99 2^1022, q the signs of the taps, p the same for the "
    "first 5 rows and opposite after: down column 0 the partial sums reach 1.71 times "
    "sum|h| t, past the doubles, then fall to 0.89 times it; the samples halved, nothing "
    "spurious is lost; entries truly past the doubles are inf; cancelled entries within "
    "50 ulps of the partial sums near 1e308",
    {"abs": 1e294, "rel": 1e-15},
)
add_idwt2(
    "idwt2_haar_hand",
    [[5.5]],
    [[-2.5]],
    [[-1.5]],
    [[0.5]],
    "haar",
    "Haar: the inverse of dwt2_haar_hand, [[1, 2], [3, 5]]",
)
add_idwt2(
    "idwt2_db3",
    [X[0:3], X[3:6]],
    [X[6:9], X[9:12]],
    [X16[12:15], X[0:3]],
    [X[3:6], X16[13:16]],
    "db3",
    "Daubechies 3, 2 by 3 coefficients each, to 4 by 6",
)
add_idwt2(
    "idwt2_db10",
    M4,
    M4[::-1],
    [r[::-1] for r in M4],
    M4,
    "db10",
    "Daubechies 10, 4 by 4 coefficients each, to 8 by 8",
    {"abs": 2e-15, "rel": 2e-15},
)
add_idwt2(
    "idwt2_subnormal",
    SUB2,
    [[0.0] * 4] * 4,
    [[0.0] * 4] * 4,
    [[0.0] * 4] * 4,
    "db2",
    "Daubechies 2 of subnormals: scaled up, each sum rounded once",
    {"abs": 0.0, "rel": 0.0},
)
add_idwt2(
    "idwt2_near_largest",
    [[0.6 * BIG]],
    [[0.0]],
    [[0.0]],
    [[0.0]],
    "haar",
    "Haar: a 0.6 times the largest double approximation alone is 0.3 times it everywhere, "
    "finite, scaled down before the first pass",
)


# Multilevel two-dimensional transform (ADR 0761): each level the two-dimensional transform of the
# last level's exact approximation, details coarsest first; rounded once at the end
def dwt2_multilevel_exact(xs, wavelet, levels):
    a, hs, vs, ds = xs, [], [], []
    for _ in range(levels):
        a, h, v, d = dwt2_exact(a, wavelet)
        hs.insert(0, h)
        vs.insert(0, v)
        ds.insert(0, d)
    return a, hs, vs, ds


def add_dwt2m(cid, x, wavelet, levels, why, tol=TOL):
    a, hs, vs, ds = dwt2_multilevel_exact(
        [[Decimal(v) for v in row] for row in x], wavelet, levels
    )
    no_ties([v for m in [a, *hs, *vs, *ds] for row in m for v in row])
    cases.append(
        {
            "id": f"dwt.{cid}",
            "op": "dwt2_multilevel",
            "args": {"samples": x, "wavelet": wavelet, "levels": levels},
            "expected": {
                "approximation": matrix(a),
                "horizontal": [matrix(m) for m in hs],
                "vertical": [matrix(m) for m in vs],
                "diagonal": [matrix(m) for m in ds],
            },
            "tol": tol,
            "source": why,
        }
    )


def add_idwt2m(cid, a, hs, vs, ds, wavelet, why, tol=TOL):
    def dec(m):
        return [[Decimal(v) for v in row] for row in m]

    y = dec(a)
    for h, v, d in zip(hs, vs, ds):
        y = idwt2_exact(y, dec(h), dec(v), dec(d), wavelet)
    no_ties([v for row in y for v in row])
    cases.append(
        {
            "id": f"dwt.{cid}",
            "op": "idwt2_multilevel",
            "args": {
                "approximation": a,
                "horizontal": hs,
                "vertical": vs,
                "diagonal": ds,
                "wavelet": wavelet,
            },
            "expected": matrix(y),
            "tol": tol,
            "source": why,
        }
    )


M8 = [
    [round(0.29 * ((5 * r + 3 * c) % 13) - 1.7 + 0.011 * r * c, 6) for c in range(8)]
    for r in range(8)
]
M8x16 = [
    [round(0.23 * ((7 * r + 2 * c) % 17) - 1.9 + 0.007 * (r - c), 6) for c in range(16)]
    for r in range(8)
]
add_dwt2m(
    "dwt2m_haar",
    [
        [1.0, 2.0, 3.0, 5.0],
        [-2.0, 0.5, 4.0, 1.0],
        [0.0, 3.0, -1.0, 2.0],
        [6.0, 1.0, 2.0, -3.0],
    ],
    "haar",
    2,
    "Haar, two levels of 4 by 4: each 2 by 2 block by hand, then the four level-1 "
    "approximations by hand",
)
add_dwt2m(
    "dwt2m_db2",
    M8,
    "db2",
    3,
    "Daubechies 2, three levels of 8 by 8, down to one coefficient of each kind",
)
add_dwt2m(
    "dwt2m_db4_8x16",
    M8x16,
    "db4",
    2,
    "Daubechies 4, two levels of 8 rows by 16 columns: 8 taps wrap the 2 rows of level 2",
)
add_dwt2m(
    "dwt2m_db10",
    M8,
    "db10",
    2,
    "Daubechies 10, two levels of 8 by 8",
    {"abs": 4e-15, "rel": 4e-15},
)
add_dwt2m(
    "dwt2m_subnormal",
    SUB2,
    "db2",
    2,
    "Daubechies 2 of subnormals, two levels: scaled up, so no level rounds to the "
    "subnormals; each result rounded once",
    {"abs": 0.0, "rel": 0.0},
)
add_dwt2m(
    "dwt2m_last_level_overflow",
    [[0.3 * BIG] * 4] * 4,
    "haar",
    2,
    "Haar of a constant 0.3 times the largest double, two levels: 0.6 times it at level 1, "
    "1.2 at level 2, past the doubles, inf; the details 0",
)
UNIT = 5e-324  # the smallest subnormal, as a float
add_dwt2m(
    "dwt2m_subnormal_twice",
    [
        [k * UNIT for k in row]
        for row in [
            [-4, 3, 1, -13],
            [36, -11, 13, -10],
            [-4, 39, -25, 11],
            [-6, 14, 21, -14],
        ]
    ],
    "db2",
    2,
    "Daubechies 2, two levels of whole multiples of the smallest subnormal: the exact "
    "approximation is nearer 13 of them; rounding level 1 to the subnormals first gives 12",
    {"abs": 0.0, "rel": 0.0},
)
add_idwt2m(
    "idwt2m_haar",
    [[4.0]],
    [[[1.0]], [[1.0, -1.0], [0.5, 0.0]]],
    [[[-2.0]], [[0.0, 2.0], [1.0, 1.0]]],
    [[[0.5]], [[-1.0, 0.0], [0.0, 3.0]]],
    "haar",
    "Haar, two levels to 4 by 4: each idwt2 by hand from the one before",
)
add_idwt2m(
    "idwt2m_db3",
    [X[0:2]],
    [[X[2:4]], [X[4:8], X16[12:16]]],
    [[X[8:10]], [X[0:4], X[8:12]]],
    [[X16[14:16]], [X16[12:16], X[4:8]]],
    "db3",
    "Daubechies 3, two levels from 1 by 2 to 4 by 8",
)
add_idwt2m(
    "idwt2m_db10",
    [[0.7]],
    [[[0.2]], [r[:2] for r in M4[:2]]],
    [[[-0.4]], [r[2:] for r in M4[:2]]],
    [[[1.1]], [r[:2] for r in M4[2:]]],
    "db10",
    "Daubechies 10, two levels from 1 by 1 to 4 by 4",
    {"abs": 4e-15, "rel": 4e-15},
)
add_idwt2m(
    "idwt2m_subnormal_twice",
    [[28 * UNIT]],
    [[[11 * UNIT]], [[-16 * UNIT, -37 * UNIT], [-34 * UNIT, -39 * UNIT]]],
    [[[UNIT]], [[-26 * UNIT, 25 * UNIT], [12 * UNIT, 33 * UNIT]]],
    [[[-19 * UNIT]], [[0.0, 9 * UNIT], [38 * UNIT, 19 * UNIT]]],
    "db2",
    "Daubechies 2, two levels of whole multiples of the smallest subnormal: rounding the "
    "level-1 approximation to the subnormals first changes the result",
    {"abs": 0.0, "rel": 0.0},
)
add_idwt2m(
    "idwt2m_subnormal",
    [r[:2] for r in SUB2[:2]],
    [[r[2:] for r in SUB2[:2]]],
    [[r[:2] for r in SUB2[2:]]],
    [[r[2:] for r in SUB2[2:]]],
    "db2",
    "Daubechies 2 of subnormals, one level as a list: scaled up, rounded once",
    {"abs": 0.0, "rel": 0.0},
)


# Two-dimensional stationary transform (ADR 0762): at level l swt's sums, the taps 2^(l-1) apart,
# along each row of the last exact approximation, then down each column; rounded once at the end
def swt_axis_exact(xs, wavelet, step):
    h, g = filters(wavelet)
    n = len(xs)
    return tuple(
        [sum(f[j] * xs[(k + step * j) % n] for j in range(len(h))) for k in range(n)]
        for f in (h, g)
    )


def iswt_axis_exact(a, d, wavelet, step):
    h, g = filters(wavelet)
    n = len(a)
    return [
        sum(
            h[j] / 2 * a[(k - step * j) % n] + g[j] / 2 * d[(k - step * j) % n]
            for j in range(len(h))
        )
        for k in range(n)
    ]


def cols(m):
    return [list(c) for c in zip(*m)]


def swt2_exact(xs, wavelet, levels):
    a, hs, vs, ds = xs, [], [], []
    for level in range(levels):
        step = 1 << level
        lo, hi = zip(*(swt_axis_exact(row, wavelet, step) for row in a))
        a, h = (
            cols(m) for m in zip(*(swt_axis_exact(c, wavelet, step) for c in cols(lo)))
        )
        v, d = (
            cols(m) for m in zip(*(swt_axis_exact(c, wavelet, step) for c in cols(hi)))
        )
        hs.insert(0, h)
        vs.insert(0, v)
        ds.insert(0, d)
    return a, hs, vs, ds


def iswt2_exact(a, hs, vs, ds, wavelet):
    levels = len(hs)
    for i, (h, v, d) in enumerate(zip(hs, vs, ds)):
        step = 1 << (levels - 1 - i)
        lo = cols(
            [iswt_axis_exact(x, y, wavelet, step) for x, y in zip(cols(a), cols(h))]
        )
        hi = cols(
            [iswt_axis_exact(x, y, wavelet, step) for x, y in zip(cols(v), cols(d))]
        )
        a = [iswt_axis_exact(x, y, wavelet, step) for x, y in zip(lo, hi)]
    return a


def add_swt2(cid, x, wavelet, levels, why, tol=TOL):
    a, hs, vs, ds = swt2_exact(
        [[Decimal(v) for v in row] for row in x], wavelet, levels
    )
    no_ties([v for m in [a, *hs, *vs, *ds] for row in m for v in row])
    cases.append(
        {
            "id": f"dwt.{cid}",
            "op": "swt2",
            "args": {"samples": x, "wavelet": wavelet, "levels": levels},
            "expected": {
                "approximation": matrix(a),
                "horizontal": [matrix(m) for m in hs],
                "vertical": [matrix(m) for m in vs],
                "diagonal": [matrix(m) for m in ds],
            },
            "tol": tol,
            "source": why,
        }
    )


def add_iswt2(cid, a, hs, vs, ds, wavelet, why, tol=TOL):
    def dec(m):
        return [[Decimal(v) for v in row] for row in m]

    y = iswt2_exact(
        dec(a),
        [dec(m) for m in hs],
        [dec(m) for m in vs],
        [dec(m) for m in ds],
        wavelet,
    )
    no_ties([v for row in y for v in row])
    cases.append(
        {
            "id": f"dwt.{cid}",
            "op": "iswt2",
            "args": {
                "approximation": a,
                "horizontal": hs,
                "vertical": vs,
                "diagonal": ds,
                "wavelet": wavelet,
            },
            "expected": matrix(y),
            "tol": tol,
            "source": why,
        }
    )


SWT2_UNITS = [[28, 11, 1, -19], [-16, -37, -34, -39], [-26, 25, 12, 33], [0, 9, 38, 19]]
SWT2_INV_UNITS = [
    [[-2, 1, 21, 36], [-38, -29, 26, 36], [-20, -15, 30, -6], [-18, 27, -20, -7]],
    [[12, 4, -34, -38], [30, 21, 27, 3], [26, -14, -4, 23], [-30, -16, -30, -4]],
    [[39, -30, -9, -8], [33, -24, 0, -19], [-39, 20, -35, -18], [0, -1, -31, 39]],
    [[20, 37, -33, 18], [-17, 3, 34, -18], [18, -27, -14, 38], [-6, 1, -17, -31]],
    [[-6, 10, -4, 22], [-11, 9, 22, 34], [-6, -37, 18, 2], [30, -3, -11, -35]],
    [[-3, 11, 22, 29], [-23, 8, 25, -19], [-13, 28, 7, 1], [14, 1, 39, 20]],
    [[-36, -29, 4, 26], [-35, 15, 21, 23], [30, -25, 4, 24], [-12, -25, -2, -34]],
]
EXACT = {"abs": 0.0, "rel": 0.0}
add_swt2(
    "swt2_haar_2x2",
    [[1.0, 2.0], [-3.0, 0.5]],
    "haar",
    1,
    "Haar, one level of 2 by 2: every sum wraps, the exact transform in decimal",
)
add_swt2(
    "swt2_haar",
    M4,
    "haar",
    2,
    "Haar, two levels of 4 by 4, the taps 2 apart at level 2",
)
add_swt2(
    "swt2_db2",
    M8,
    "db2",
    3,
    "Daubechies 2, three levels of 8 by 8, the taps 4 apart last",
)
add_swt2(
    "swt2_db4_8x16",
    M8x16,
    "db4",
    2,
    "Daubechies 4, two levels of 8 rows by 16 columns: 8 taps 2 apart wrap the 8 rows twice",
)
add_swt2(
    "swt2_db10",
    M4,
    "db10",
    2,
    "Daubechies 10, two levels of 4 by 4: 20 taps wrap often",
    {"abs": 4e-15, "rel": 4e-15},
)
add_swt2(
    "swt2_subnormal",
    SUB2,
    "db2",
    2,
    "Daubechies 2 of subnormals, two levels: scaled up, so no level rounds to the "
    "subnormals; each result rounded once",
    EXACT,
)
add_swt2(
    "swt2_subnormal_twice",
    [[k * UNIT for k in row] for row in SWT2_UNITS],
    "db2",
    2,
    "Daubechies 2, two levels of whole multiples of the smallest subnormal: rounding level "
    "1 to the subnormals first changes the result",
    EXACT,
)
add_swt2(
    "swt2_partial_sums_near_largest",
    PEAK_X,
    "db10",
    1,
    "Daubechies 10, one level of 20 by 20 near the largest double: the second pass's "
    "partial sums pass the largest double unless the level is scaled as dwt2; the cancelled "
    "entries to about 50 ulps of those sums",
    {"abs": 1e294, "rel": 1e-15},
)
add_swt2(
    "swt2_last_level_overflow",
    [[0.3 * BIG] * 4] * 4,
    "haar",
    2,
    "Haar of a constant 0.3 times the largest double, two levels: 0.6 times it at level 1, "
    "1.2 at level 2, past the doubles, inf; the details 0",
)
add_iswt2(
    "iswt2_haar",
    M4,
    [[r[::-1] for r in M4]],
    [M4[::-1]],
    [[r[::-1] for r in M4[::-1]]],
    "haar",
    "Haar, one level of 4 by 4, the exact inverse sums in decimal",
)
add_iswt2(
    "iswt2_db3",
    [r[:8] for r in M8x16[:4]],
    [[r[8:] for r in M8x16[:4]], [r[:8] for r in M8x16[4:]]],
    [[r[8:] for r in M8x16[4:]], [r[:8] for r in M8[:4]]],
    [[r[:8] for r in M8[4:]], [r[::-1] for r in M8[:4]]],
    "db3",
    "Daubechies 3, two levels of 4 by 8, the taps 2 apart first",
)
add_iswt2(
    "iswt2_db10",
    M4,
    [M4[::-1], [r[::-1] for r in M4]],
    [M4, M4[::-1]],
    [[r[::-1] for r in M4[::-1]], M4],
    "db10",
    "Daubechies 10, two levels of 4 by 4",
    {"abs": 4e-15, "rel": 4e-15},
)
add_iswt2(
    "iswt2_subnormal_twice",
    *([[k * UNIT for k in row] for row in m] for m in SWT2_INV_UNITS[:1]),
    *(
        [[[k * UNIT for k in row] for row in m] for m in SWT2_INV_UNITS[i::3]]
        for i in (1, 2, 3)
    ),
    "db2",
    "Daubechies 2, two levels of whole multiples of the smallest subnormal: "
    "rounding the level-1 approximation to the subnormals first changes the result",
    EXACT,
)
G10 = [1 if v > 0 else -1 for v in filters("db10")[1]]
ISWT2_COL_A = [0.0] * 20
ISWT2_COL_H = [0.0] * 20
for j in range(20):
    ISWT2_COL_A[(10 - j) % 20] = 0.5 * BIG * H10[j]
    ISWT2_COL_H[(10 - j) % 20] = 0.5 * BIG * G10[j]
add_iswt2(
    "iswt2_partial_sums_near_largest",
    [[v, v] for v in ISWT2_COL_A],
    [[[v, v] for v in ISWT2_COL_H]],
    [[[0.0, 0.0]] * 20],
    [[[0.0, 0.0]] * 20],
    "db10",
    "Daubechies 10, one level of 20 rows by 2 equal columns: half the largest double with the "
    "signs of the halved taps puts row 10's sum down the columns at sum |h| times it, past the "
    "largest double, while the result along the rows is that over sqrt(2), finite; so the "
    "level must be scaled as idwt2",
    {"abs": 1e294, "rel": 1e-15},
)
add_iswt2(
    "iswt2_near_largest",
    [[0.5 * BIG, -0.25 * BIG], [0.375 * BIG, 0.5 * BIG]],
    [[[BIG, 0.5 * BIG], [-0.75 * BIG, BIG]]],
    [[[-BIG, BIG], [0.625 * BIG, 0.5 * BIG]]],
    [[[0.875 * BIG, -0.5 * BIG], [BIG, -BIG]]],
    "db2",
    "Daubechies 2, one level of 2 by 2 near the largest double: scaled down once",
    {"abs": 1e294, "rel": 1e-15},
)


def err(cid, why, op="dwt", **args):
    base = (
        {"samples": [1.0, 2.0], "wavelet": "haar"}
        if op == "dwt"
        else {"approximation": [1.0], "detail": [2.0], "wavelet": "haar"}
    )
    base.update(args)
    cases.append(
        {
            "id": f"dwt.{cid}",
            "op": op,
            "args": base,
            "error": "invalid_argument",
            "source": why,
        }
    )


err("odd", "samples must have an even length", samples=[1.0, 2.0, 3.0])
err("empty", "samples must not be empty", samples=[])
err("unknown_wavelet", "only haar and db2 to db10", wavelet="db11")
err("db1_wavelet", "Daubechies 1 is named haar", wavelet="db1")
err(
    "inverse_lengths",
    "approximation and detail must be as long",
    op="idwt",
    detail=[1.0, 2.0],
)
err(
    "inverse_longer_approximation",
    "approximation and detail must be as long",
    op="idwt",
    approximation=[1.0, 2.0],
)
err(
    "inverse_empty",
    "coefficients must not be empty",
    op="idwt",
    approximation=[],
    detail=[],
)


def err_multi(cid, why, op="dwt_multilevel", **args):
    base = (
        {"samples": [1.0, 2.0, 3.0, 4.0], "wavelet": "haar", "levels": 2}
        if op == "dwt_multilevel"
        else {"coefficients": [[1.0], [2.0], [3.0, 4.0]], "wavelet": "haar"}
    )
    base.update(args)
    cases.append(
        {
            "id": f"dwt.{cid}",
            "op": op,
            "args": base,
            "error": "invalid_argument",
            "source": why,
        }
    )


err_multi("multilevel_zero_levels", "levels must be at least 1", levels=0)
err_multi("multilevel_negative_levels", "levels must be at least 1", levels=-1)
err_multi(
    "multilevel_too_many_levels", "4 samples hold two levels, not three", levels=3
)
err_multi(
    "multilevel_length", "12 samples are not divisible by 2^3", samples=X, levels=3
)
err_multi("multilevel_empty", "samples must not be empty", samples=[])
err_multi("multilevel_unknown_wavelet", "only haar and db2 to db10", wavelet="db11")
err_multi(
    "multilevel_not_finite", "samples must be finite", samples=[1.0, "nan", 3.0, 4.0]
)
err_multi(
    "multilevel_intermediate_overflow",
    "Haar of 0.9 BIG: a_1 = 1.27 BIG is past the doubles before the last level (ADR 0741)",
    samples=[0.9 * BIG] * 4,
)
err_multi(
    "multilevel_inverse_one_array",
    "coefficients need at least two arrays",
    op="idwt_multilevel",
    coefficients=[[1.0]],
)
err_multi(
    "multilevel_inverse_none",
    "coefficients need at least two arrays",
    op="idwt_multilevel",
    coefficients=[],
)
err_multi(
    "multilevel_inverse_first_lengths",
    "the first two arrays must be as long",
    op="idwt_multilevel",
    coefficients=[[1.0], [2.0, 3.0], [4.0, 5.0, 6.0, 7.0]],
)
err_multi(
    "multilevel_inverse_doubling",
    "each later array must be twice the one before",
    op="idwt_multilevel",
    coefficients=[[1.0], [2.0], [3.0, 4.0, 5.0]],
)
err_multi(
    "multilevel_inverse_doubling_last",
    "each later array must be twice the one before",
    op="idwt_multilevel",
    coefficients=[[1.0], [2.0], [3.0, 4.0], [5.0, 6.0]],
)
err_multi(
    "multilevel_inverse_empty",
    "the first arrays must not be empty",
    op="idwt_multilevel",
    coefficients=[[], []],
)
err_multi(
    "multilevel_inverse_not_finite",
    "coefficients must be finite",
    op="idwt_multilevel",
    coefficients=[[1.0], [2.0], [3.0, "inf"]],
)
err_multi(
    "multilevel_inverse_intermediate_overflow",
    "Haar inverse of (BIG, BIG) gives sqrt2 BIG, past the doubles, before the last level "
    "(ADR 0741)",
    op="idwt_multilevel",
    coefficients=[[BIG], [BIG], [0.0, 0.0]],
)


def err_swt(cid, why, op="swt", **args):
    base = (
        {"samples": [1.0, 2.0, 3.0, 4.0], "wavelet": "haar", "levels": 2}
        if op == "swt"
        else {"coefficients": [[1.0, 2.0], [3.0, 4.0]], "wavelet": "haar"}
    )
    base.update(args)
    cases.append(
        {
            "id": f"dwt.{cid}",
            "op": op,
            "args": base,
            "error": "invalid_argument",
            "source": why,
        }
    )


err_swt("swt_zero_levels", "levels must be at least 1", levels=0)
err_swt("swt_too_many_levels", "4 samples hold two levels, not three", levels=3)
err_swt("swt_length", "12 samples are not divisible by 2^3", samples=X, levels=3)
err_swt("swt_empty", "samples must not be empty", samples=[])
err_swt("swt_unknown_wavelet", "only haar and db2 to db10", wavelet="db11")
err_swt("swt_not_finite", "samples must be finite", samples=[1.0, "inf", 3.0, 4.0])
err_swt(
    "swt_intermediate_overflow",
    "Haar of 0.9 BIG: a_1 = 1.27 BIG is past the doubles before the last level",
    samples=[0.9 * BIG] * 4,
)
err_swt(
    "iswt_one_array",
    "coefficients need at least two arrays",
    op="iswt",
    coefficients=[[1.0, 2.0]],
)
err_swt(
    "iswt_lengths",
    "the arrays must be as long as each other",
    op="iswt",
    coefficients=[[1.0, 2.0], [3.0, 4.0, 5.0, 6.0]],
)
err_swt(
    "iswt_divisible",
    "two levels need a length divisible by 4",
    op="iswt",
    coefficients=[[1.0, 2.0], [3.0, 4.0], [5.0, 6.0]],
)
err_swt("iswt_empty", "the arrays must not be empty", op="iswt", coefficients=[[], []])
err_swt(
    "iswt_not_finite",
    "coefficients must be finite",
    op="iswt",
    coefficients=[[1.0, "nan"], [3.0, 4.0]],
)
err_swt("iswt_unknown_wavelet", "only haar and db2 to db10", op="iswt", wavelet="db1")
err_swt(
    "iswt_intermediate_overflow",
    "Haar inverse: the first level gives a_1[0] = 4 BIG/(2 sqrt2) = sqrt2 BIG, past the "
    "doubles before the last level",
    op="iswt",
    coefficients=[[BIG] * 4, [BIG, BIG, -BIG, -BIG], [0.0] * 4],
)


def err_wpt(cid, why, op="wpt", **args):
    base = (
        {"samples": [1.0, 2.0, 3.0, 4.0], "wavelet": "haar", "levels": 2}
        if op == "wpt"
        else {"coefficients": [[1.0], [2.0], [3.0], [4.0]], "wavelet": "haar"}
    )
    base.update(args)
    cases.append(
        {
            "id": f"dwt.{cid}",
            "op": op,
            "args": base,
            "error": "invalid_argument",
            "source": why,
        }
    )


err_wpt("wpt_zero_levels", "levels must be at least 1", levels=0)
err_wpt("wpt_too_many_levels", "4 samples hold two levels, not three", levels=3)
err_wpt("wpt_length", "12 samples are not divisible by 2^3", samples=X, levels=3)
err_wpt("wpt_empty", "samples must not be empty", samples=[])
err_wpt("wpt_unknown_wavelet", "only haar and db2 to db10", wavelet="db11")
err_wpt("wpt_not_finite", "samples must be finite", samples=[1.0, "nan", 3.0, 4.0])
err_wpt("wpt_unknown_order", "order is natural or frequency", order="sequency")
err_wpt(
    "wpt_intermediate_overflow",
    "Haar of 0.9 BIG: a = 1.27 BIG is past the doubles before the last level",
    samples=[0.9 * BIG] * 4,
)
err_wpt(
    "wpt_detail_overflow",
    "Haar of 0.9 BIG alternating in sign: the detail node d = 1.27 BIG is past the doubles "
    "before the last level, and the detail is split too",
    samples=[0.9 * BIG, -0.9 * BIG] * 2,
)
err_wpt(
    "iwpt_one_array",
    "coefficients need at least two arrays",
    op="iwpt",
    coefficients=[[1.0, 2.0]],
)
err_wpt(
    "iwpt_three_arrays",
    "the nodes of a level are a power of 2",
    op="iwpt",
    coefficients=[[1.0], [2.0], [3.0]],
)
err_wpt(
    "iwpt_six_arrays",
    "the nodes of a level are a power of 2",
    op="iwpt",
    coefficients=[[1.0]] * 6,
)
err_wpt(
    "iwpt_lengths",
    "every node is as long as the others",
    op="iwpt",
    coefficients=[[1.0], [2.0], [3.0], [4.0, 5.0]],
)
err_wpt("iwpt_empty", "the arrays must not be empty", op="iwpt", coefficients=[[], []])
err_wpt(
    "iwpt_not_finite",
    "coefficients must be finite",
    op="iwpt",
    coefficients=[[1.0], [2.0], ["inf"], [4.0]],
)
err_wpt("iwpt_unknown_wavelet", "only haar and db2 to db10", op="iwpt", wavelet="db1")
err_wpt("iwpt_unknown_order", "order is natural or frequency", op="iwpt", order="")
err_wpt(
    "iwpt_intermediate_overflow",
    "Haar inverse: the last pair of nodes joins to sqrt2 BIG, past the doubles before the "
    "last level",
    op="iwpt",
    coefficients=[[0.0], [0.0], [BIG], [BIG]],
)


def err_dwt2(cid, why, op="dwt2", **args):
    base = (
        {"samples": [[1.0, 2.0], [3.0, 4.0]], "wavelet": "haar"}
        if op == "dwt2"
        else {
            "approximation": [[1.0]],
            "horizontal": [[2.0]],
            "vertical": [[3.0]],
            "diagonal": [[4.0]],
            "wavelet": "haar",
        }
    )
    base.update(args)
    cases.append(
        {
            "id": f"dwt.{cid}",
            "op": op,
            "args": base,
            "error": "invalid_argument",
            "source": why,
        }
    )


err_dwt2("dwt2_odd_rows", "3 rows: the rows must be even", samples=[[1.0, 2.0]] * 3)
err_dwt2(
    "dwt2_odd_columns",
    "3 columns: the columns must be even",
    samples=[[1.0, 2.0, 3.0]] * 2,
)
err_dwt2("dwt2_empty", "samples must not be empty", samples=[])
err_dwt2("dwt2_empty_rows", "rows of no samples", samples=[[], []])
err_dwt2(
    "dwt2_ragged",
    "rows of different lengths",
    samples=[[1.0, 2.0], [3.0, 4.0, 5.0, 6.0]],
)
err_dwt2(
    "dwt2_not_finite", "samples must be finite", samples=[[1.0, "nan"], [3.0, 4.0]]
)
err_dwt2("dwt2_unknown_wavelet", "only haar and db2 to db10", wavelet="db11")
err_dwt2(
    "idwt2_shape",
    "the four arrays must have the same shape",
    op="idwt2",
    diagonal=[[4.0, 5.0]],
)
err_dwt2(
    "idwt2_rows",
    "the four arrays must have the same number of rows",
    op="idwt2",
    vertical=[[3.0], [3.0]],
)
err_dwt2("idwt2_empty", "the arrays must not be empty", op="idwt2", approximation=[])
err_dwt2(
    "idwt2_ragged",
    "rows of different lengths",
    op="idwt2",
    approximation=[[1.0], [1.0, 2.0]],
)
err_dwt2(
    "idwt2_not_finite", "coefficients must be finite", op="idwt2", horizontal=[["-inf"]]
)
err_dwt2(
    "idwt2_unknown_wavelet", "only haar and db2 to db10", op="idwt2", wavelet="db1"
)


def err_dwt2m(cid, why, op="dwt2_multilevel", **args):
    base = (
        {"samples": [[1.0, 2.0, 3.0, 4.0]] * 4, "wavelet": "haar", "levels": 2}
        if op == "dwt2_multilevel"
        else {
            "approximation": [[1.0]],
            "horizontal": [[[2.0]], [[2.0] * 2] * 2],
            "vertical": [[[3.0]], [[3.0] * 2] * 2],
            "diagonal": [[[4.0]], [[4.0] * 2] * 2],
            "wavelet": "haar",
        }
    )
    base.update(args)
    cases.append(
        {
            "id": f"dwt.{cid}",
            "op": op,
            "args": base,
            "error": "invalid_argument",
            "source": why,
        }
    )


err_dwt2m("dwt2m_zero_levels", "levels must be at least 1", levels=0)
err_dwt2m("dwt2m_too_many_levels", "4 by 4 holds two levels, not three", levels=3)
err_dwt2m(
    "dwt2m_columns", "6 columns are not divisible by 2^2", samples=[[1.0] * 6] * 4
)
err_dwt2m("dwt2m_rows", "6 rows are not divisible by 2^2", samples=[[1.0] * 4] * 6)
err_dwt2m("dwt2m_empty", "samples must not be empty", samples=[])
err_dwt2m(
    "dwt2m_ragged", "rows of different lengths", samples=[[1.0] * 4] * 3 + [[1.0] * 2]
)
err_dwt2m(
    "dwt2m_not_finite",
    "samples must be finite",
    samples=[[1.0] * 4] * 3 + [["inf"] * 4],
)
err_dwt2m("dwt2m_unknown_wavelet", "only haar and db2 to db10", wavelet="db11")
err_dwt2m(
    "dwt2m_intermediate_overflow",
    "Haar of a constant 0.6 times the largest double: the level-1 approximation is 1.2 "
    "times it, past the doubles before the last level",
    samples=[[0.6 * BIG] * 4] * 4,
)
err_dwt2m(
    "idwt2m_counts",
    "the three lists must hold the same count",
    op="idwt2_multilevel",
    diagonal=[[[4.0]]],
)
err_dwt2m(
    "idwt2m_none",
    "at least one level",
    op="idwt2_multilevel",
    horizontal=[],
    vertical=[],
    diagonal=[],
)
err_dwt2m(
    "idwt2m_shape",
    "level 1 must be 2 by 2",
    op="idwt2_multilevel",
    vertical=[[[3.0]], [[3.0] * 2] * 3],
)
err_dwt2m(
    "idwt2m_first_shape",
    "level 0 must be the approximation's shape",
    op="idwt2_multilevel",
    horizontal=[[[2.0, 2.0]], [[2.0] * 2] * 2],
)
err_dwt2m(
    "idwt2m_not_finite",
    "coefficients must be finite",
    op="idwt2_multilevel",
    approximation=[["nan"]],
)
err_dwt2m(
    "idwt2m_unknown_wavelet",
    "only haar and db2 to db10",
    op="idwt2_multilevel",
    wavelet="db1",
)
err_dwt2m(
    "idwt2m_intermediate_overflow",
    "Haar: the largest double in all four 1 by 1 arrays joins to twice it, past the doubles "
    "before the last level",
    op="idwt2_multilevel",
    approximation=[[BIG]],
    horizontal=[[[BIG]], [[0.0] * 2] * 2],
    vertical=[[[BIG]], [[0.0] * 2] * 2],
    diagonal=[[[BIG]], [[0.0] * 2] * 2],
)


def err_swt2(cid, why, op="swt2", **args):
    base = (
        {"samples": [[1.0, 2.0, 3.0, 4.0]] * 4, "wavelet": "haar", "levels": 2}
        if op == "swt2"
        else {
            "approximation": [[1.0] * 4] * 4,
            "horizontal": [[[2.0] * 4] * 4] * 2,
            "vertical": [[[3.0] * 4] * 4] * 2,
            "diagonal": [[[4.0] * 4] * 4] * 2,
            "wavelet": "haar",
        }
    )
    base.update(args)
    cases.append(
        {
            "id": f"dwt.{cid}",
            "op": op,
            "args": base,
            "error": "invalid_argument",
            "source": why,
        }
    )


err_swt2("swt2_zero_levels", "levels must be at least 1", levels=0)
err_swt2("swt2_too_many_levels", "4 by 4 holds two levels, not three", levels=3)
err_swt2("swt2_columns", "6 columns are not divisible by 2^2", samples=[[1.0] * 6] * 4)
err_swt2("swt2_rows", "6 rows are not divisible by 2^2", samples=[[1.0] * 4] * 6)
err_swt2("swt2_empty", "samples must not be empty", samples=[])
err_swt2(
    "swt2_ragged", "rows of different lengths", samples=[[1.0] * 4] * 3 + [[1.0] * 2]
)
err_swt2(
    "swt2_not_finite", "samples must be finite", samples=[[1.0] * 4] * 3 + [["inf"] * 4]
)
err_swt2("swt2_unknown_wavelet", "only haar and db2 to db10", wavelet="db11")
err_swt2(
    "swt2_intermediate_overflow",
    "Haar of a constant 0.6 times the largest double: the level-1 approximation is 1.2 "
    "times it, past the doubles before the last level",
    samples=[[0.6 * BIG] * 4] * 4,
)
err_swt2(
    "iswt2_counts",
    "the three lists must hold the same count",
    op="iswt2",
    diagonal=[[[4.0] * 4] * 4],
)
err_swt2(
    "iswt2_none",
    "at least one level",
    op="iswt2",
    horizontal=[],
    vertical=[],
    diagonal=[],
)
err_swt2(
    "iswt2_shape",
    "every array the approximation's shape",
    op="iswt2",
    vertical=[[[3.0] * 4] * 4, [[3.0] * 4] * 2],
)
err_swt2(
    "iswt2_divisible",
    "two levels need rows divisible by 4, not 2",
    op="iswt2",
    approximation=[[1.0] * 4] * 2,
    horizontal=[[[2.0] * 4] * 2] * 2,
    vertical=[[[3.0] * 4] * 2] * 2,
    diagonal=[[[4.0] * 4] * 2] * 2,
)
err_swt2(
    "iswt2_not_finite",
    "coefficients must be finite",
    op="iswt2",
    approximation=[[1.0] * 4] * 3 + [["nan"] * 4],
)
err_swt2(
    "iswt2_unknown_wavelet", "only haar and db2 to db10", op="iswt2", wavelet="db1"
)
RHO = [1.0, 1.0, -1.0, -1.0]
err_swt2(
    "iswt2_intermediate_overflow",
    "Haar, two levels of 4 by 4: the largest double everywhere in the approximation, and "
    "signs of period 4 down the columns in horizontal, along the rows in vertical and both "
    "in diagonal; the level-1 approximation reaches twice the largest double, past the "
    "doubles before the last level",
    op="iswt2",
    approximation=[[BIG] * 4] * 4,
    horizontal=[[[r * BIG] * 4 for r in RHO], [[0.0] * 4] * 4],
    vertical=[[[c * BIG for c in RHO]] * 4, [[0.0] * 4] * 4],
    diagonal=[[[r * c * BIG for c in RHO] for r in RHO], [[0.0] * 4] * 4],
)


doc = {
    "schema": 1,
    "suite": "dwt",
    "description": "Discrete wavelet transform, periodic, one level and multilevel, in one and "
    "two dimensions, the stationary transform in one and two dimensions, and the packet "
    "transform (conventions: Discrete wavelet transform, Two-dimensional discrete wavelet "
    "transform, Multilevel two-dimensional discrete wavelet transform, Stationary wavelet "
    "transform, Two-dimensional stationary wavelet transform, Wavelet packet transform; "
    "ADRs 0736, 0741, 0743, 0756, 0757, 0759, 0760, 0761 and 0762).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "dwt.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/dwt.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
