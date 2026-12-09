"""Writes vectors/cases/wavelet_denoise.json, stdlib only.

Wavelet denoising by the universal threshold (conventions: Wavelet denoising; ADR 0744),
decimated or with the stationary transform (ADR 0758), and in two dimensions,
each level along every row then down every column (ADR 0763). The
taps come from sqrt(2) and sqrt(3) in decimal, and every level of the transform is
taken exactly at that precision. kappa = 1/Phi^-1(3/4) comes from bisection on the normal
distribution, Phi(z) = (1 + erf(z/sqrt2))/2 with erf from its Taylor series and pi from Machin's
formula; the noise is kappa times the median of |d_1|, the threshold noise * sqrt(2 ln N); the
shrinkage and the inverse transform are exact, rounded once to doubles. Each case checks that
no detail coefficient is within 1e-9 of the threshold relative to it, so the code's rounding
cannot flip a decision (the code computes on samples scaled to a top in [2^960, 2^961), ADRs
0745 and 0747, so this holds in the subnormals too). Each value is rounded once by float(), which rounds a Decimal correctly,
an exact tie half to even. A value within 1e-45 of a tie between two doubles but not at it would
round on the side the 60 digits' error chose, so each is checked to be either exactly a tie or
farther from one; no case comes that near (a snap to the tie, tried for ADR 0745, never fired).

Run from the repo root: python vectors/generators/wavelet_denoise.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import pathlib
import sys
from decimal import Decimal, getcontext

getcontext().prec = 60
import math
S2, S3 = Decimal(2).sqrt(), Decimal(3).sqrt()
TAPS = {
    "haar": [1 / S2, 1 / S2],
    "db2": [(1 + S3) / (4 * S2), (3 + S3) / (4 * S2), (3 - S3) / (4 * S2), (1 - S3) / (4 * S2)],
}
TOL = {"abs": 1e-14, "rel": 1e-14}
BIG = 1.7976931348623157e308
cases = []


def atan_inverse(m):
    # atan(1/m) = sum (-1)^k / ((2k + 1) m^(2k + 1))
    total, term, k = Decimal(0), Decimal(1) / m, 0
    while abs(term) > Decimal(10) ** -45:
        total += term / (2 * k + 1) * (-1 if k % 2 else 1)
        term /= m * m
        k += 1
    return total


PI = 16 * atan_inverse(5) - 4 * atan_inverse(239)


def erf(x):
    # 2/sqrt(pi) sum (-1)^n x^(2n + 1) / (n! (2n + 1))
    total, power, n = Decimal(0), x, 0
    while abs(power) > Decimal(10) ** -45:
        total += power / (2 * n + 1)
        n += 1
        power = -power * x * x / n
    return 2 / PI.sqrt() * total


def phi(z):
    return (1 + erf(z / S2)) / 2


lo, hi = Decimal(0), Decimal(1)
for _ in range(150):
    mid = (lo + hi) / 2
    lo, hi = (mid, hi) if phi(mid) < Decimal(3) / 4 else (lo, mid)
KAPPA = 1 / ((lo + hi) / 2)
assert float(KAPPA) == 1.4826022185056018  # the Hampel filter's constant, ADR 0742


def filters(wavelet):
    h = TAPS[wavelet]
    return h, [h[-1 - j] if j % 2 == 0 else -h[-1 - j] for j in range(len(h))]


def forward(xs, wavelet):
    h, g = filters(wavelet)
    n = len(xs)
    a = [sum(h[j] * xs[(2 * k + j) % n] for j in range(len(h))) for k in range(n // 2)]
    d = [sum(g[j] * xs[(2 * k + j) % n] for j in range(len(h))) for k in range(n // 2)]
    return a, d


def inverse(a, d, wavelet):
    h, g = filters(wavelet)
    n = 2 * len(a)
    y = [Decimal(0)] * n
    for k in range(len(a)):
        for j in range(len(h)):
            y[(2 * k + j) % n] += h[j] * a[k] + g[j] * d[k]
    return y


def enc(v):
    # a double past the largest is written as the vectors' "inf"
    return v if abs(v) != float("inf") else ("inf" if v > 0 else "-inf")


def rounded(v, wavelet):
    # once to a double, an exact tie half to even; never within 1e-45 of a tie but not at it
    # (see the module docstring)
    f = float(v)
    if not math.isfinite(f):
        return f
    for g in (math.nextafter(f, -math.inf), math.nextafter(f, math.inf)):
        if not math.isfinite(g):
            continue
        tie = (Decimal(f) + Decimal(g)) / 2
        near = abs(v - tie) <= Decimal("1e-45") * max(abs(tie), Decimal(2) ** -1074)
        assert v == tie or not near, (wavelet, "a value near a tie between two doubles", v)
    return f


def swt_forward(xs, wavelet, step):
    # the stationary transform's level at this step (ADR 0757)
    h, g = filters(wavelet)
    n = len(xs)
    return ([sum(f[j] * xs[(k + step * j) % n] for j in range(len(h))) for k in range(n)]
            for f in (h, g))


def swt_inverse(a, d, wavelet, step):
    h, g = filters(wavelet)
    n = len(a)
    return [sum(h[j] / 2 * a[(k - step * j) % n] + g[j] / 2 * d[(k - step * j) % n]
                for j in range(len(h))) for k in range(n)]


def denoise(x, wavelet, levels, threshold, mode, stationary=False):
    a, ds = [Decimal(v) for v in x], []
    for level in range(levels):
        a, d = swt_forward(a, wavelet, 1 << level) if stationary else forward(a, wavelet)
        ds.insert(0, d)
    m = sorted(abs(v) for v in ds[-1])
    k = len(m)
    med = m[k // 2] if k % 2 else (m[k // 2 - 1] + m[k // 2]) / 2
    noise = KAPPA * med
    lam = Decimal(threshold) if threshold is not None else noise * (2 * Decimal(len(x)).ln()).sqrt()
    near = [v for d in ds for v in d if lam > 0 and abs(abs(v) - lam) <= lam * Decimal("1e-9")]
    assert not near, ("a coefficient is too near the threshold", near)
    shrunk = []
    for d in ds:
        if mode == "soft":
            shrunk.append([0 if abs(v) <= lam else v - lam * (1 if v > 0 else -1) for v in d])
        else:
            shrunk.append([0 if abs(v) <= lam else v for v in d])
    for i, d in enumerate(shrunk):
        d = [Decimal(v) for v in d]
        if stationary:
            a = swt_inverse(a, d, wavelet, 1 << (levels - 1 - i))
        else:
            a = inverse(a, d, wavelet)
    return [rounded(v, wavelet) for v in a], float(lam) + 0.0, float(noise)  # -0 as 0


def add(cid, x, wavelet, levels, why, threshold=None, mode=None, tol=TOL, stationary=False):
    y, lam, noise = denoise(x, wavelet, levels, threshold, mode or "soft", stationary)
    args = {"samples": x, "wavelet": wavelet, "levels": levels}
    if threshold is not None:
        args["threshold"] = threshold
    if mode is not None:
        args["mode"] = mode
    if stationary:
        args["stationary"] = True
    cases.append({"id": f"wavelet_denoise.{cid}", "op": "wavelet_denoise", "args": args,
                  "expected": {"samples": y, "threshold": enc(lam), "noise": enc(noise)},
                  "tol": tol, "source": why})


# a step at an odd index with small, fixed perturbations: the finest details are mostly noise
WIGGLE = [0.03, -0.05, 0.02, 0.04, -0.01, -0.03, 0.05, -0.02,
          0.01, 0.06, -0.04, 0.02, -0.06, 0.03, 0.0, -0.01]
STEP = [(0.0 if i < 5 else 2.0) + WIGGLE[i] for i in range(16)]
RAMP = [0.25 * i + WIGGLE[i % 16] * (1 if i < 16 else -1) for i in range(32)]

add("haar_soft", STEP, "haar", 2,
    "Haar, two levels, universal threshold, soft (ADR 0744): the details at the step survive "
    "shrunk (d_1 at samples 4 and 5, d_2 at samples 4 to 7), the rest go to 0; decimal")
add("haar_hard", STEP, "haar", 2,
    "Haar, two levels, universal threshold, hard: the surviving details are kept whole; decimal "
    "at 40 digits", mode="hard")
add("db2_soft", RAMP, "db2", 3,
    "Daubechies 2, three levels of 32 samples, universal threshold, soft; the wrap from 7.75 back "
    "to 0 makes large details that survive; decimal")
add("db2_hard", RAMP, "db2", 3,
    "Daubechies 2, three levels of 32 samples, universal threshold, hard; decimal",
    mode="hard")
add("odd_count", STEP[:10], "db2", 1,
    "Daubechies 2, one level of 10 samples: d_1 has 5 coefficients, the median the middle one; "
    "decimal")
add("given_threshold", RAMP, "db2", 2,
    "Daubechies 2, two levels, the threshold given as 0.1, soft; the noise is still reported; "
    "decimal", threshold=0.1)
add("given_threshold_hard", STEP, "haar", 1,
    "Haar, one level, the threshold given as 0.05, hard; decimal", threshold=0.05,
    mode="hard")
add("zero_threshold", STEP, "db2", 2,
    "A threshold of 0 shrinks nothing: the samples come back (to rounding); decimal",
    threshold=0.0)
add("huge_threshold", STEP, "haar", 2,
    "A threshold above every detail keeps only a_2: each group of 4 samples becomes its mean; "
    "decimal", threshold=1e6)
add("constant", [1.5] * 8, "haar", 3,
    "A constant: every detail 0, so the noise and the threshold are 0 and the samples come back")
add("noise_past_the_doubles", [0.6 * BIG, -0.6 * BIG] * 4, "haar", 1,
    "Haar of +-0.6 BIG: every d_1 = 0.85 BIG, the noise 1.26 BIG and the threshold 2.57 BIG "
    "are past the doubles (reported inf, ADR 0744), every detail goes to 0 and with a_1 = 0 the "
    "samples are 0", tol={"abs": 0.0, "rel": 1e-15})
add("detail_past_the_doubles", [BIG, -BIG], "haar", 1,
    "Haar of +-BIG: d_1 = sqrt2 BIG is past the doubles, but shrunk by the given BIG it is "
    "(sqrt2 - 1) BIG, so the samples are +-(1 - 1/sqrt2) BIG (ADR 0745); the noise is inf",
    threshold=BIG, tol={"abs": 0.0, "rel": 1e-15})
add("approximation_past_the_doubles", [0.9 * BIG] * 4, "haar", 2,
    "A constant 0.9 BIG at two levels: a_1 = 1.27 BIG, which dwt_multilevel refuses, but the "
    "denoiser works on the scaled samples (ADR 0745); every detail 0, the samples come back",
    tol={"abs": 0.0, "rel": 1e-15})
SUBNORMAL = [k * 5e-324 for k in (3, 1, 7, 5, 13, 1, 1, 3)]
add("subnormal", SUBNORMAL, "haar", 1,
    "Haar of (3, 1, 7, 5, 13, 1, 1, 3) times 2^-1074: d_1 = (2, 2, 12, -2)/sqrt2 ulps, noise "
    "2.10 ulps, threshold 4.28, so the 8.49 survives shrunk; rounding d_1 to the subnormals "
    "first would give noise 0 (ADR 0745); decimal, rounded once to the subnormals",
    tol={"abs": 0.0, "rel": 1e-15})
add("negative_zero_threshold", STEP, "haar", 1,
    "A threshold of -0 is 0: the samples come back, the threshold reported as 0", threshold=-0.0)
HUGE2 = [2.0**1000, 2.0**1000, 0.0, 1.3 * 2.0**-60]
add("small_beside_huge", HUGE2, "haar", 1,
    "A threshold of 0 beside a top near 2^1000: the samples come back, the small one too, which "
    "scaled into [1, 2) was subnormal and came back 4e-5 off (ADR 0747); decimal",
    threshold=0.0, tol={"abs": 0.0, "rel": 1e-15})
add("small_detail_kept", HUGE2, "haar", 1,
    "Hard, the threshold 0.97 times the pair (0, y)'s detail y/sqrt2, beside a top near 2^1000: "
    "kept, the samples come back (ADR 0747); decimal",
    threshold=0.97 * HUGE2[3] / math.sqrt(2), mode="hard", tol={"abs": 0.0, "rel": 1e-15})
add("small_detail_removed", HUGE2, "haar", 1,
    "Hard, the threshold 1.03 times the pair (0, y)'s detail: removed, the pair becomes "
    "(y/2, y/2) (ADR 0747); decimal",
    threshold=1.03 * HUGE2[3] / math.sqrt(2), mode="hard", tol={"abs": 0.0, "rel": 1e-15})
add("negative_near_the_largest", [-0.9 * BIG] * 4, "haar", 2,
    "A constant -0.9 BIG at two levels: the scale comes from the largest magnitude, not the "
    "largest value; every detail 0, the samples come back", tol={"abs": 0.0, "rel": 1e-15})
add("six_levels_near_the_largest", [-0.9 * BIG] * 64, "haar", 6,
    "A constant -0.9 BIG at six levels: a_6 = -7.2 BIG, so the scaled top needs room below the "
    "largest double (ADR 0747); every detail 0, the samples come back, to twelve rounded haar "
    "steps", tol={"abs": 0.0, "rel": 3e-15})
add("tiny_threshold_beside_huge", [0.9 * BIG, 0.0, 0.5, 0.25], "haar", 1,
    "A threshold of 3 times 2^-1074 beside a top near the largest double is reported as given, "
    "not scaled down to 0 and back (ADR 0747); decimal", threshold=3 * 5e-324,
    tol={"abs": 0.0, "rel": 1e-15})
add("far_below_the_top", [2.0**1022, 2.0**1022, 0.0, 1.3 * 2.0**-959], "haar", 1,
    "A threshold of 0, a sample 2^-1981 times the top: normal once the top is scaled to "
    "[2^960, 2^961), so the samples come back (ADR 0749); decimal",
    threshold=0.0, tol={"abs": 0.0, "rel": 1e-15})
add("given_threshold_past_the_doubles", [3e-320, 1e-320, 0.0, 2e-320], "haar", 1,
    "A given threshold of 1 beside subnormal samples scales past the doubles: every detail "
    "removed, the pairs averaged, the threshold reported as 1 (ADR 0749); decimal",
    threshold=1.0, mode="hard", tol={"abs": 0.0, "rel": 1e-15})
add("largest_last", [1.0, 2.0, 0.0, 0.9 * BIG], "haar", 1,
    "A threshold of 0 with the largest magnitude last: the scale comes from every sample, the "
    "samples come back (ADR 0749); decimal", threshold=0.0, tol={"abs": 0.0, "rel": 1e-15})

# translation-invariant denoising, the stationary transform shrunk (ADR 0758)
add("stationary_haar_soft", STEP, "haar", 2,
    "Stationary Haar, two levels, universal threshold, soft (ADR 0758): the noise from all 16 "
    "finest details, the threshold noise sqrt(2 ln 16); decimal", stationary=True)
add("stationary_db2_hard", STEP, "db2", 2,
    "Stationary Daubechies 2, two levels, universal threshold, hard (a Haar case lands on an "
    "exact tie between two doubles); decimal", mode="hard",
    stationary=True)
add("stationary_db2_soft", RAMP, "db2", 3,
    "Stationary Daubechies 2, three levels of 32 samples, the last at step 4, universal "
    "threshold, soft; decimal", stationary=True)
add("stationary_db2_shifted", RAMP[3:] + RAMP[:3], "db2", 3,
    "As stationary_db2_soft with the samples rotated by 3: the result is rotated by 3 too, "
    "as the decimated denoiser's is not; decimal", stationary=True)
add("stationary_given_threshold", RAMP, "db2", 2,
    "Stationary Daubechies 2, two levels, the threshold given as 0.1, hard; decimal",
    threshold=0.1, mode="hard", stationary=True)
add("stationary_zero_threshold", STEP, "db2", 2,
    "Stationary, a threshold of 0 shrinks nothing: the samples come back (to rounding); "
    "decimal", threshold=0.0, stationary=True)
add("stationary_huge_threshold", STEP, "haar", 2,
    "Stationary Haar, a threshold above every detail keeps only a_2: each sample becomes the "
    "mean of the 7 around it weighted 1, 2, 3, 4, 3, 2, 1 over 16; decimal", threshold=1e6,
    stationary=True)
add("stationary_near_the_largest", [-0.9 * BIG] * 64, "haar", 6,
    "Stationary, a constant -0.9 BIG at six levels: a_6 = -7.2 BIG, so the scaled top needs "
    "room below the largest double (ADR 0747); every detail 0, the samples come back",
    tol={"abs": 0.0, "rel": 3e-15}, stationary=True)
add("stationary_subnormal", SUBNORMAL, "db2", 1,
    "Stationary Daubechies 2 of (3, 1, 7, 5, 13, 1, 1, 3) times 2^-1074, one level: shrunk on "
    "the scaled samples (ADR 0745); decimal, rounded once to the subnormals (with Haar a sample "
    "is an exact tie)",
    tol={"abs": 0.0, "rel": 1e-15}, stationary=True)


# two-dimensional denoising (ADR 0763): each level along every row, then down every column


def columns(m):
    return [list(c) for c in zip(*m)]


def forward2(x, wavelet, step, stationary):
    # one level: low and high along each row, then down each column of both
    def one(v):
        return list(swt_forward(v, wavelet, step)) if stationary else forward(v, wavelet)

    rows = [one(r) for r in x]
    lo, hi = [r[0] for r in rows], [r[1] for r in rows]
    a, h = (columns(m) for m in zip(*(one(c) for c in columns(lo))))
    v, d = (columns(m) for m in zip(*(one(c) for c in columns(hi))))
    return a, h, v, d


def inverse2(a, h, v, d, wavelet, step, stationary):
    # one level back: down each column (a with h, v with d), then along each row
    def one(p, q):
        return swt_inverse(p, q, wavelet, step) if stationary else inverse(p, q, wavelet)

    lo = columns([one(p, q) for p, q in zip(columns(a), columns(h))])
    hi = columns([one(p, q) for p, q in zip(columns(v), columns(d))])
    return [one(p, q) for p, q in zip(lo, hi)]


def shrink(m, lam, mode):
    if mode == "soft":
        return [[0 if abs(v) <= lam else v - lam * (1 if v > 0 else -1) for v in r] for r in m]
    return [[0 if abs(v) <= lam else v for v in r] for r in m]


def denoise2(x, wavelet, levels, threshold, mode, stationary):
    a, details = [[Decimal(v) for v in r] for r in x], []
    for level in range(levels):
        a, h, v, d = forward2(a, wavelet, 1 << level, stationary)
        details.insert(0, (h, v, d))
    m = sorted(abs(v) for r in details[-1][2] for v in r)
    k = len(m)
    med = m[k // 2] if k % 2 else (m[k // 2 - 1] + m[k // 2]) / 2
    noise = KAPPA * med
    n = len(x) * len(x[0])
    lam = Decimal(threshold) if threshold is not None else noise * (2 * Decimal(n).ln()).sqrt()
    near = [v for hvd in details for m in hvd for r in m for v in r
            if lam > 0 and abs(abs(v) - lam) <= lam * Decimal("1e-9")]
    assert not near, ("a coefficient is too near the threshold", near)
    for i, hvd in enumerate(details):
        h, v, d = (shrink(m, lam, mode) for m in hvd)
        a = inverse2(a, h, v, d, wavelet, 1 << (levels - 1 - i), stationary)
    return [[rounded(v, wavelet) for v in r] for r in a], float(lam) + 0.0, float(noise)


def add2(cid, x, wavelet, levels, why, threshold=None, mode=None, tol=TOL, stationary=False):
    y, lam, noise = denoise2(x, wavelet, levels, threshold, mode or "soft", stationary)
    args = {"samples": x, "wavelet": wavelet, "levels": levels}
    if threshold is not None:
        args["threshold"] = threshold
    if mode is not None:
        args["mode"] = mode
    if stationary:
        args["stationary"] = True
    cases.append({"id": f"wavelet_denoise2.{cid}", "op": "wavelet_denoise2", "args": args,
                  "expected": {"samples": [[enc(v) for v in r] for r in y], "threshold": enc(lam),
                               "noise": enc(noise)},
                  "tol": tol, "source": why})


# a disk-like step with small, fixed perturbations
def image(rows, cols):
    return [[(2.0 if (r - 3) ** 2 + (c - 4) ** 2 < 8 else 0.0) + WIGGLE[(5 * r + 3 * c) % 16]
             for c in range(cols)] for r in range(rows)]


IMG8 = image(8, 8)
IMG16 = image(16, 16)
IMG4x8 = image(4, 8)

add2("haar_soft", IMG8, "haar", 2,
     "Haar, two levels of 8 by 8, universal threshold, soft (ADR 0763): the noise from the 16 "
     "finest diagonal details, the threshold noise sqrt(2 ln 64); decimal")
add2("db2_hard_8", IMG8, "db2", 2,
     "Daubechies 2, two levels of 8 by 8, universal threshold, hard (with Haar a sample lands "
     "on an exact tie between two doubles); decimal", mode="hard")
add2("db2_soft", IMG16, "db2", 3,
     "Daubechies 2, three levels of 16 by 16, universal threshold, soft; decimal")
add2("db2_hard", IMG16, "db2", 2,
     "Daubechies 2, two levels of 16 by 16, universal threshold, hard; decimal", mode="hard")
add2("rectangular", IMG4x8, "db2", 1,
     "Daubechies 2, one level of 4 by 8: 8 finest diagonal details, the median of the middle "
     "two; N = 32; decimal")
add2("given_threshold", IMG8, "db2", 2,
     "Daubechies 2, two levels, the threshold given as 0.1, soft; the noise is still reported; "
     "decimal", threshold=0.1)
add2("zero_threshold", IMG8, "db2", 2,
     "A threshold of 0 shrinks nothing: the samples come back (to rounding); decimal",
     threshold=0.0)
add2("huge_threshold", IMG8, "haar", 2,
     "A threshold above every detail keeps only a_2: each 4 by 4 block becomes its mean; "
     "decimal", threshold=1e6)
add2("constant", [[1.5] * 4] * 4, "haar", 2,
     "A constant: every detail 0, so the noise and the threshold are 0 and the samples come back")
add2("noise_past_the_doubles", [[0.6 * BIG, -0.6 * BIG], [-0.6 * BIG, 0.6 * BIG]], "haar", 1,
     "Haar of a +-0.6 BIG checkerboard: the diagonal detail 1.2 BIG, the noise and the threshold "
     "are past the doubles (reported inf), every detail goes to 0 and with a_1 = 0 the samples "
     "are 0", tol={"abs": 0.0, "rel": 1e-15})
add2("approximation_past_the_doubles", [[0.9 * BIG] * 4] * 4, "haar", 2,
     "A constant 0.9 BIG at two levels: a_1 = 1.8 BIG, which dwt2_multilevel refuses, but the "
     "denoiser works on the scaled samples (ADR 0747); every detail 0, the samples come back",
     tol={"abs": 0.0, "rel": 1e-15})
add2("five_levels_near_the_largest", [[-0.9 * BIG] * 32] * 32, "haar", 5,
     "A constant -0.9 BIG at five levels: a_5 = -28.8 BIG, so the scaled top needs room below "
     "the largest double; every detail 0, the samples come back, to rounded haar steps",
     tol={"abs": 0.0, "rel": 3e-15})
SUB2 = [[k * 5e-324 for k in r] for r in ((3, 1, 7, 5), (13, 1, 1, 3), (2, 9, 4, 4), (6, 0, 1, 8))]
add2("subnormal", SUB2, "db2", 1,
     "Daubechies 2 of a 4 by 4 of small multiples of 2^-1074, one level: shrunk on the scaled "
     "samples (ADR 0745), so the noise is not lost to rounding; decimal, rounded once to the "
     "subnormals", tol={"abs": 0.0, "rel": 1e-15})
add2("given_threshold_hard", IMG8, "db2", 1,
     "Daubechies 2, one level, the threshold given as 0.05, hard; decimal", threshold=0.05, mode="hard")

add2("stationary_haar_soft", IMG8, "haar", 2,
     "Stationary Haar, two levels of 8 by 8, universal threshold, soft (ADR 0763): the noise "
     "from all 64 finest diagonal details; decimal", stationary=True)
add2("stationary_db2_hard", IMG8, "db2", 2,
     "Stationary Daubechies 2, two levels, universal threshold, hard; decimal", mode="hard",
     stationary=True)
add2("stationary_db2_soft", IMG16, "db2", 3,
     "Stationary Daubechies 2, three levels of 16 by 16, the last at step 4, universal "
     "threshold, soft; decimal", stationary=True)
SHIFTED = [r[3:] + r[:3] for r in IMG16[5:] + IMG16[:5]]
add2("stationary_db2_shifted", SHIFTED, "db2", 3,
     "As stationary_db2_soft with the rows rotated by 5 and the columns by 3: the result is "
     "rotated the same way; decimal", stationary=True)
add2("stationary_given_threshold", IMG8, "db2", 2,
     "Stationary Daubechies 2, two levels, the threshold given as 0.1, hard; decimal",
     threshold=0.1, mode="hard", stationary=True)
add2("stationary_huge_threshold", IMG8, "db2", 1,
     "Stationary Daubechies 2, one level, a threshold above every detail keeps only a_1: each "
     "sample becomes a weighted mean of the 7 by 7 around it (with Haar, the 3 by 3 weighted "
     "1, 2, 1 by 1, 2, 1 over 16, a sample lands on an exact tie between two doubles); decimal",
     threshold=1e6, stationary=True)
add2("stationary_near_the_largest", [[-0.9 * BIG] * 16] * 16, "haar", 4,
     "Stationary, a constant -0.9 BIG at four levels: a_4 = -14.4 BIG; every detail 0, the "
     "samples come back", tol={"abs": 0.0, "rel": 3e-15}, stationary=True)
add2("stationary_rectangular", IMG4x8, "db2", 2,
     "Stationary Daubechies 2, two levels of 4 by 8, universal threshold, soft; N = 32; "
     "decimal", stationary=True)


def err2(cid, why, **args):
    base = {"samples": IMG8, "wavelet": "haar", "levels": 2}
    base.update(args)
    cases.append({"id": f"wavelet_denoise2.{cid}", "op": "wavelet_denoise2", "args": base,
                  "error": "invalid_argument", "source": why})


err2("unknown_mode", "mode must be soft or hard", mode="garrote")
err2("negative_threshold", "the threshold must be at least 0", threshold=-0.1)
err2("infinite_threshold", "the threshold must be finite", threshold="inf")
err2("nan_threshold", "the threshold must be finite", threshold="nan")
err2("zero_levels", "levels must be at least 1, as dwt2_multilevel", levels=0)
err2("rows", "4 rows are not divisible by 2^3, as dwt2_multilevel", samples=IMG4x8, levels=3)
err2("columns", "6 columns are not divisible by 2^2", samples=[r[:6] for r in IMG8])
err2("unknown_wavelet", "only haar and db2 to db10", wavelet="db11")
err2("not_finite", "samples must be finite", samples=[[1.0, "nan"], [3.0, 4.0]], levels=1)
err2("ragged", "the rows must have the same length",
     samples=[[1.0, 2.0], [3.0, 4.0, 5.0, 6.0]], levels=1)
err2("empty", "samples must not be empty", samples=[], levels=1)
err2("stationary_rows", "4 rows are not divisible by 2^3, as swt2", samples=IMG4x8,
     levels=3, stationary=True)
err2("stationary_unknown_mode", "mode must be soft or hard, stationary too", mode="Soft",
     stationary=True)


def err(cid, why, **args):
    base = {"samples": STEP[:8], "wavelet": "haar", "levels": 2}
    base.update(args)
    cases.append({"id": f"wavelet_denoise.{cid}", "op": "wavelet_denoise", "args": base,
                  "error": "invalid_argument", "source": why})


err("unknown_mode", "mode must be soft or hard", mode="garrote")
err("negative_threshold", "the threshold must be at least 0", threshold=-0.1)
err("infinite_threshold", "the threshold must be finite", threshold="inf")
err("nan_threshold", "the threshold must be finite", threshold="nan")
err("zero_levels", "levels must be at least 1, as dwt_multilevel", levels=0)
err("length", "8 samples are not divisible by 2^4, as dwt_multilevel", levels=4)
err("unknown_wavelet", "only haar and db2 to db10", wavelet="db11")
err("not_finite", "samples must be finite", samples=[1.0, "nan", 3.0, 4.0])
err("minus_infinite_threshold", "the threshold must be finite", threshold="-inf")
err("capital_mode", "mode is soft or hard, lower case", mode="Soft")
err("empty", "samples must not be empty, as dwt_multilevel", samples=[])
err("negative_levels", "levels must be at least 1, as dwt_multilevel", levels=-1)
err("stationary_length", "8 samples are not divisible by 2^4, as swt", levels=4,
    stationary=True)
err("stationary_unknown_mode", "mode must be soft or hard, stationary too", mode="garrote",
    stationary=True)

doc = {
    "schema": 1,
    "suite": "wavelet_denoise",
    "description": "Wavelet denoising by the universal threshold, decimated or stationary, "
                   "in one and two dimensions (conventions: Wavelet denoising and Two-dimensional "
                   "wavelet denoising; ADRs 0744, 0758 and 0763).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "wavelet_denoise.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/wavelet_denoise.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
