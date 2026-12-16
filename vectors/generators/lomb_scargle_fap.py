"""Writes vectors/cases/lomb_scargle_fap.json from first principles, using only the Python standard
library.

It does not import NumPy or SignalForge.

- False alarm: P1 = (1 - z)^((N - d)/2), d = 3 centered and 2 not, then 1 - (1 - P1)^M. When the
  exponent is whole, z is a short decimal and the whole expression is computed exactly with
  fractions.Fraction, then rounded once to a float; a half exponent uses math.sqrt of an exact
  fraction (M = 1 only).
- False-alarm level (the inverse): by-hand cases where the exponents are whole or halves, and
  round trips through the exact table above (the probability is the exact false alarm of a
  decimal z, rounded once; the expected value is that z).
- Baluev false alarm (ADR 0098): 1 - (1 - P1) e^-tau with the gamma ratio from math.lgamma (the
  code uses a recurrence instead) and the variance of the times from math.fsum; one case is
  written out by hand at N = 4, where the exponent (N_K - 1)/2 is 0.
- Baluev false-alarm level (ADR 0099): round trips through the Baluev values above, and the ends.
- Bootstrap maxima (ADR 0101): a constant uncentered series, by the least-squares fit.
- Frequency grid: k / (oversampling * T) for k = 1 .. K with K counted by hand from f_max * T *
  oversampling, which the cases choose so the count is clear (whole or well away from whole).

Run from the repo root: python vectors/generators/lomb_scargle_fap.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write (numbers
within 1e-14, since C math libraries can differ in the last bit).
"""

import json
import math
import pathlib
import sys
from fractions import Fraction

cases = []
TOL = {"abs": 0, "rel": 1e-12}  # relative only: some values are 1e-97


def add(op, cid, args, expected, source):
    cases.append({"id": f"{op}.{cid}", "op": op, "args": args, "expected": expected, "tol": TOL,
                  "source": source})


def err(op, cid, args, source):
    cases.append({"id": f"{op}.{cid}", "op": op, "args": args, "error": "invalid_argument",
                  "source": source})


def fap_exact(z, n, m, center):
    """Exact 1 - (1 - (1 - z)^e)^m for a whole e = (n - d)/2, z given as a decimal string."""
    d = 3 if center else 2
    assert (n - d) % 2 == 0
    p1 = (1 - Fraction(z)) ** ((n - d) // 2)
    return float(1 - (1 - p1) ** m)


FA = "lomb_scargle_false_alarm"
EXACT = [
    ("half_n13", "0.5", 13, 1, True),          # (1/2)^5
    ("half_n13_m10", "0.5", 13, 10, True),
    ("n12_uncentered", "0.5", 12, 1, False),   # (1/2)^5, d = 2
    ("small_z", "0.01", 101, 1, True),         # 0.99^49
    ("tiny_p1_many", "0.9", 203, 1000, True),  # 0.1^100: 1 - (1 - p)^M needs log1p/expm1
    ("tiny_p1_one", "0.9", 203, 1, True),
    ("mid_m200", "0.2", 43, 200, True),        # 0.8^20 over 200 frequencies
    ("zero_power", "0", 13, 7, True),          # P1 = 1, so 1
    ("unit_power", "1", 13, 5, True),          # P1 = 0, so 0
    ("min_n_centered", "0.3", 5, 1, True),     # e = 1: 0.7
    ("min_n_uncentered", "0.3", 4, 3, False),  # e = 1: 1 - 0.3^3
]
for cid, z, n, m, center in EXACT:
    args = {"power": float(z), "num_samples": n}
    if m != 1:
        args["num_frequencies"] = m
    if not center:
        args["center"] = False
    d = 3 if center else 2
    add(FA, cid, args, fap_exact(z, n, m, center),
        f"exact fractions: 1 - (1 - (1 - {z})^{(n - d) // 2})^{m}")

# Half exponents, M = 1: (1 - z)^(e/2) = sqrt((1 - z)^e).
add(FA, "half_exponent", {"power": 0.75, "num_samples": 4}, math.sqrt(0.25),
    "N = 4 centered: (1 - 0.75)^(1/2) = 0.5")
add(FA, "half_exponent_n10", {"power": 0.36, "num_samples": 10},
    math.sqrt(float(Fraction(16, 25) ** 7)), "N = 10 centered: 0.64^(7/2) = 0.8^7")

err(FA, "power_above_one", {"power": 1.5, "num_samples": 10}, "z must be in [0, 1]")
err(FA, "power_negative", {"power": -0.1, "num_samples": 10}, "z must be in [0, 1]")
err(FA, "power_nan", {"power": "nan", "num_samples": 10}, "z must be in [0, 1]")
err(FA, "n_too_small_centered", {"power": 0.5, "num_samples": 3}, "N >= 4 when centered")
err(FA, "n_too_small_uncentered", {"power": 0.5, "num_samples": 2, "center": False},
    "N >= 3 when not centered")
err(FA, "zero_frequencies", {"power": 0.5, "num_samples": 10, "num_frequencies": 0}, "M >= 1")

FL = "lomb_scargle_false_alarm_level"
for cid, z, n, m, center in EXACT:
    if cid == "zero_power":
        continue  # p = 1 is the end case below; its inverse is 0, not the z = 0 it came from
    args = {"probability": fap_exact(z, n, m, center), "num_samples": n}
    if m != 1:
        args["num_frequencies"] = m
    if not center:
        args["center"] = False
    add(FL, cid, args, float(z), f"round trip: the probability is the exact false alarm of z = {z}")
add(FL, "n5", {"probability": 0.3, "num_samples": 5}, 0.7,
    "by hand: N = 5 centered, M = 1: z = 1 - p")
add(FL, "n7", {"probability": 0.25, "num_samples": 7}, 0.5,
    "by hand: N = 7 centered, M = 1: z = 1 - sqrt(p) = 1 - 1/2")
add(FL, "n5_m2", {"probability": 0.75, "num_samples": 5, "num_frequencies": 2}, 0.5,
    "by hand: P1 = 1 - (1 - 0.75)^(1/2) = 1/2, then z = 1 - P1")
add(FL, "n4_uncentered", {"probability": 0.2, "num_samples": 4, "center": False}, 0.8,
    "by hand: N = 4 not centered, d = 2: z = 1 - p")
add(FL, "zero_probability", {"probability": 0.0, "num_samples": 13, "num_frequencies": 7}, 1.0,
    "by hand: only z = 1 is never exceeded")
add(FL, "unit_probability", {"probability": 1.0, "num_samples": 13, "num_frequencies": 7}, 0.0,
    "by hand: noise always exceeds z = 0")
# ADR 0893: P1 = 1 - (1 - p)^(1/M) rounds to 0 for a tiny p; it is p/M to within p
add(FL, "tiny_probability", {"probability": 2.0**-1074, "num_samples": 2155, "num_frequencies": 4},
    0.5, "by hand: P1 = 2^-1076 to within 2^-1074, z = 1 - P1^(2/2152) = 1 - 1/2")
add(FL, "tiny_probability_many_frequencies",
    {"probability": 2.0**-1060, "num_samples": 2163, "num_frequencies": 2**20}, 0.5,
    "by hand: P1 = 2^-1080 to within 2^-1060, z = 1 - P1^(2/2160) = 1 - 1/2")
err(FL, "probability_above_one", {"probability": 1.5, "num_samples": 10}, "p must be in [0, 1]")
err(FL, "probability_negative", {"probability": -0.1, "num_samples": 10}, "p must be in [0, 1]")
err(FL, "probability_nan", {"probability": "nan", "num_samples": 10}, "p must be in [0, 1]")
err(FL, "n_too_small_centered", {"probability": 0.5, "num_samples": 3}, "N >= 4 when centered")
err(FL, "n_too_small_uncentered", {"probability": 0.5, "num_samples": 2, "center": False},
    "N >= 3 when not centered")
err(FL, "zero_frequencies", {"probability": 0.5, "num_samples": 10, "num_frequencies": 0},
    "M >= 1")

FB = "lomb_scargle_false_alarm_baluev"


def baluev(z, times, fmax, center=True):
    n = len(times)
    d, h = (3, 1) if center else (2, 0)
    nk, nh = n - d, n - h
    p1 = (1 - z) ** (nk / 2)
    mean = math.fsum(times) / n
    var = math.fsum((t - mean) ** 2 for t in times) / n
    g = math.sqrt(2 / nh) * math.exp(math.lgamma(nh / 2) - math.lgamma((nh - 1) / 2))
    tau = fmax * math.sqrt(4 * math.pi * var) * g * (1 - z) ** ((nk - 1) / 2) * math.sqrt(nh * z / 2)
    return -math.expm1(math.log1p(-p1) - tau)


# N = 4 centered, times 0..3: var 5/4, N_H = 3, gamma = sqrt(2/3) * (sqrt(pi)/2), (1 - z)^0 = 1.
hand_tau = math.sqrt(4 * math.pi * 1.25) * math.sqrt(2 / 3) * (math.sqrt(math.pi) / 2) * math.sqrt(0.75)
add(FB, "hand_n4", {"power": 0.5, "times": [0, 1, 2, 3], "max_frequency": 1},
    1 - (1 - math.sqrt(0.5)) * math.exp(-hand_tau),
    "by hand: P1 = sqrt(1/2), tau = sqrt(5 pi) sqrt(2/3) (sqrt(pi)/2) sqrt(3/4)")
uneven = [0.0, 0.7, 1.1, 2.9, 3.0, 4.6, 5.2, 7.5, 8.1, 9.9, 10.4, 12.0, 13.3, 15.8, 16.1, 19.0]
even = [k / 10 for k in range(100)]
for cid, z, times, fmax, center in (
    ("uneven_mid", 0.4, uneven, 2.0, True),
    ("uneven_high", 0.8, uneven, 2.0, True),
    ("uneven_uncentered", 0.6, uneven, 0.5, False),
    ("even_100_small", 0.25, even, 5.0, True),   # result about 1e-3
    ("even_100_tiny", 0.6, even, 5.0, True),     # result about 1e-18: needs log1p/expm1
    ("even_101_odd", 0.3, even + [10.0], 5.0, True),
    ("min_uncentered", 0.5, [0, 1, 3], 1.0, False),
):
    args = {"power": z, "times": times, "max_frequency": fmax}
    if not center:
        args["center"] = False
    add(FB, cid, args, baluev(z, times, fmax, center),
        "Baluev (2008) alias-free form, gamma ratio from math.lgamma, variance from math.fsum")
add(FB, "zero_power", {"power": 0.0, "times": uneven, "max_frequency": 2.0}, 1.0,
    "by hand: P1 = 1, so 1")
add(FB, "unit_power", {"power": 1.0, "times": uneven, "max_frequency": 2.0}, 0.0,
    "by hand: P1 = 0 and (1 - z)^((N_K - 1)/2) = 0, so tau = 0 and the value is 0")
err(FB, "power_above_one", {"power": 1.5, "times": uneven, "max_frequency": 1}, "z in [0, 1]")
err(FB, "power_nan", {"power": "nan", "times": uneven, "max_frequency": 1}, "z in [0, 1]")
err(FB, "too_few_centered", {"power": 0.5, "times": [0, 1, 2], "max_frequency": 1},
    "N >= 4 when centered")
err(FB, "too_few_uncentered", {"power": 0.5, "times": [0, 1], "max_frequency": 1,
                               "center": False}, "N >= 3 when not centered")
err(FB, "equal_times", {"power": 0.5, "times": [2, 2, 2, 2], "max_frequency": 1},
    "times all equal")
err(FB, "inf_time", {"power": 0.5, "times": [0, 1, 2, "inf"], "max_frequency": 1},
    "times must be finite")
err(FB, "zero_max", {"power": 0.5, "times": uneven, "max_frequency": 0}, "f_max > 0")
err(FB, "inf_max", {"power": 0.5, "times": uneven, "max_frequency": "inf"}, "f_max finite")

# The inverse (ADR 0099): round trips, p = F(z) from the generator's own F, expected z.
FBL = "lomb_scargle_false_alarm_level_baluev"
LTOL = {"abs": 0, "rel": 1e-9}  # the root inherits the slope of F
for cid, z, times, fmax, center in (
    ("uneven_mid", 0.4, uneven, 2.0, True),
    ("uneven_high", 0.8, uneven, 2.0, True),
    ("uneven_uncentered", 0.6, uneven, 0.5, False),
    ("even_100_small", 0.25, even, 5.0, True),
    ("even_100_tiny", 0.6, even, 5.0, True),
    ("even_101_odd", 0.3, even + [10.0], 5.0, True),
):  # not N = d + 1: there F stays above 0 and is not monotone, so a round trip can miss

    args = {"probability": baluev(z, times, fmax, center), "times": times, "max_frequency": fmax}
    if not center:
        args["center"] = False
    cases.append({"id": f"{FBL}.{cid}", "op": FBL, "args": args, "expected": z, "tol": LTOL,
                  "source": f"round trip: the probability is the Baluev value of z = {z} "
                            "(math.lgamma route)"})
add(FBL, "unit_probability", {"probability": 1.0, "times": uneven, "max_frequency": 2.0}, 0.0,
    "by hand: F(0) = 1 is not above 1, so 0")
add(FBL, "zero_probability", {"probability": 0.0, "times": uneven, "max_frequency": 2.0}, 1.0,
    "by hand: F(z) > 0 for every z < 1, so bisection closes on 1")
add(FBL, "below_f_at_one", {"probability": 0.5, "times": [0, 1, 2, 3], "max_frequency": 1},
    1.0, "by hand: N = 4 centered, tau = 3.51 sqrt(z) (sqrt(5 pi) sqrt(2/3) (sqrt(pi)/2) sqrt(3/2)); "
    "every midpoint bisection visits is at least 1/2, where F >= 1 - exp(-3.51 sqrt(1/2)) > 0.9 "
    "> 0.5, so it moves lo up every step and ends at 1")
err(FBL, "probability_above_one", {"probability": 1.5, "times": uneven, "max_frequency": 1},
    "p in [0, 1]")
err(FBL, "probability_nan", {"probability": "nan", "times": uneven, "max_frequency": 1},
    "p in [0, 1]")
err(FBL, "too_few_centered", {"probability": 0.5, "times": [0, 1, 2], "max_frequency": 1},
    "N >= 4 when centered")
err(FBL, "equal_times", {"probability": 0.5, "times": [2, 2, 2, 2], "max_frequency": 1},
    "times all equal")
err(FBL, "zero_max", {"probability": 0.5, "times": uneven, "max_frequency": 0}, "f_max > 0")

# Bootstrap maxima (ADR 0101): only seed-independent results. A constant series, not centered,
# is the same on every draw, so each peak is the original's, found from the least-squares fit
# a cos(wt) + b sin(wt): P = (a sum(y cos) + b sum(y sin)) / 2, standard 2P / sum(y^2).
def fit_standard(t, y, f):
    w = 2 * math.pi * f
    c = [math.cos(w * v) for v in t]
    s = [math.sin(w * v) for v in t]
    gcc, gss = math.fsum(x * x for x in c), math.fsum(x * x for x in s)
    gcs = math.fsum(x * z for x, z in zip(c, s))
    bc, bs = math.fsum(v * x for v, x in zip(y, c)), math.fsum(v * x for v, x in zip(y, s))
    det = gcc * gss - gcs * gcs
    a, b = (gss * bc - gcs * bs) / det, (gcc * bs - gcs * bc) / det
    return (a * bc + b * bs) / math.fsum(v * v for v in y)


BS = "lomb_scargle_bootstrap"
bt, bf = [0.0, 0.7, 1.9, 3.2, 4.0, 5.5], [0.13, 0.31, 0.47]
peak = max(fit_standard(bt, [2.0] * 6, f) for f in bf)
for seed in (1, 2):
    add(BS, f"constant_uncentered_seed{seed}", {"times": bt, "values": [2.0] * 6,
        "frequencies": bf, "draws": 3, "seed": seed, "center": False}, [peak] * 3,
        "least-squares fit by hand: every draw of a constant series is the series")
for cid, args, why in (
    ("zero_draws", {"values": [1, 2, 3, 4, 5, 7], "draws": 0}, "draws >= 1"),
    ("no_frequencies", {"values": [1, 2, 3, 4, 5, 7], "frequencies": []}, "frequencies not empty"),
    ("constant_centered", {"values": [2.0] * 6}, "the values cannot be normalized when centered"),
    ("length_mismatch", {"values": [1, 2, 3]}, "times and values differ in length"),
    ("nan_value", {"values": [1, 2, "nan", 4, 5, 7]}, "values finite"),
    ("negative_seed", {"values": [1, 2, 3, 4, 5, 7], "seed": -1}, "seed is a count, >= 0"),
):
    err(BS, cid, {"times": bt, "frequencies": bf, "draws": 2, "seed": 1} | args, why)

FR = "lomb_scargle_frequencies"
add(FR, "default", {"times": [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10]},
    [k / 50 for k in range(1, 28)],
    "T = 10, df = 1/50, f_max = 11/20 = 27.5 df: k = 1..27")
add(FR, "oversampling_1", {"times": [3, 0.5, 2.5], "oversampling": 1},
    [k / 2.5 for k in range(1, 2)], "T = 2.5, df = 0.4, f_max = 3/5 = 1.5 df: k = 1")
add(FR, "max_frequency", {"times": [0, 0.3, 1.7, 4], "oversampling": 2, "max_frequency": 1},
    [k / 8 for k in range(1, 9)], "T = 4, df = 1/8, f_max = 1 = 8 df exactly: k = 1..8")
add(FR, "unsorted_negative", {"times": [1, -1, 0.25], "oversampling": 4, "max_frequency": 0.9},
    [k / 8 for k in range(1, 8)], "T = 2, df = 1/8, f_max = 7.2 df: k = 1..7")
add(FR, "empty", {"times": [0, 1], "oversampling": 1, "max_frequency": 0.5}, [],
    "T = 1, df = 1, f_max = 0.5 df: no frequencies")
err(FR, "one_time", {"times": [1]}, "at least 2 times")
err(FR, "equal_times", {"times": [2, 2, 2]}, "T = 0")
err(FR, "inf_time", {"times": [0, "inf"]}, "times must be finite")
err(FR, "zero_oversampling", {"times": [0, 1], "oversampling": 0}, "oversampling > 0")
err(FR, "negative_max", {"times": [0, 1], "max_frequency": -1}, "f_max > 0")
err(FR, "too_many", {"times": [0, 1], "oversampling": 1e6, "max_frequency": 100},
    "K = 10^8 > 10^7")
err(FR, "oversampling_overflows", {"times": [0, 3], "oversampling": 1e308},
    "oversampling*T = 3e308 overflows, so df rounds to 0 and K = f_max/df is unbounded > 10^7")
add(FR, "oversampling_tiny", {"times": [0, 3], "oversampling": 5e-324}, [],
    "df = 1/(5e-324*3) > f_max = 1/3 (it overflows to inf): no frequencies")



def grid(times, oversampling, k, why, max_frequency=None):
    """Frequencies j/(oversampling*T), j = 1..k, rounded once from the exact rationals."""
    t = [Fraction(v) for v in times]
    span = max(t) - min(t)
    args = {"times": times, "oversampling": oversampling}
    if max_frequency is not None:
        args["max_frequency"] = max_frequency
    add(FR, why[0], args, [float(j / (Fraction(oversampling) * span)) for j in range(1, k + 1)],
        why[1])


# times near the top of the doubles (ADR 0652): T, 2T and oversampling*T must not overflow
grid([0, 1, 2.0**1023, 3], 5, 10, ("huge_times", "T = 2^1023, df = 1/(5 T), f_max = 4/(2T) = "
     "10 df: k = 1..10; 2T overflows"))
grid([-(2.0**1023), 0, 2.0**1023], 1, 1, ("overflowing_span", "T = 2^1024 (overflows), "
     "df = 2^-1024, f_max = 3/(2T) = 1.5 df: k = 1"))
grid([0, 2.0**1023], 4, 32, ("oversampling_span_overflows", "T = 2^1023, oversampling*T = "
     "2^1025 overflows, df = 2^-1025, f_max = 2^-1020 = 32 df: k = 1..32"), 2.0**-1020)
grid([0, 2.0**30], 2.0**1000, 3, ("huge_oversampling", "T = 2^30, oversampling*T = 2^1030 "
     "overflows, df = 2^-1030, f_max = 3 df: k = 1..3"), 3 * 2.0**-1030)
grid([-(2.0**1023), 2.0**1023], 2.0**-10, 3, ("overflowing_span_small_oversampling", "T = 2^1024 "
     "(overflows), oversampling*T = 2^1014, df = 2^-1014, f_max = 3 df: k = 1..3"), 3 * 2.0**-1014)

doc = {
    "schema": 1,
    "suite": "lomb_scargle_fap",
    "description": "Lomb-Scargle false-alarm probability, its inverse level, the Baluev estimate "
    "and frequency grid (conventions: Spectra, Lomb-Scargle false-alarm probability and frequency "
    "grid, Lomb-Scargle false-alarm level, Baluev false-alarm probability and level, bootstrap "
    "maxima; ADRs 0062, 0082, 0098, 0099 and 0101).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "lomb_scargle_fap.json"


def same(a, b):
    if isinstance(a, dict) and isinstance(b, dict):
        return a.keys() == b.keys() and all(same(a[k], b[k]) for k in a)
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(same(x, y) for x, y in zip(a, b))
    if isinstance(a, float | int) and isinstance(b, float | int) and not isinstance(a, bool):
        return a == b or abs(a - b) <= 1e-14 * max(abs(a), abs(b))
    return a == b


def render(d):
    head = json.dumps({k: v for k, v in d.items() if k != "cases"}, indent=2)[:-2]
    body = ",\n".join("    " + json.dumps(c) for c in d["cases"])
    return head + ',\n  "cases": [\n' + body + "\n  ]\n}\n"


if "--check" in sys.argv:
    if not out.exists() or not same(json.loads(out.read_text(encoding="utf-8")), doc):
        print(f"{out.name} is out of date: run python vectors/generators/lomb_scargle_fap.py")
        sys.exit(1)
    print(f"{out.name} matches")
else:
    out.write_text(render(doc), encoding="utf-8", newline="\n")
    print(f"wrote {out.name}: {len(cases)} cases")
