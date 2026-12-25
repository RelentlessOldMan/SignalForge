"""Writes vectors/cases/analog_modulation.json, stdlib only.

Analog modulation at complex baseband: AM with carrier, FM and PM, each with its demodulator
(conventions: Analog modulation; ADR 0764), and single-sideband AM, its analytic signal by a
60-digit decimal DFT with Marple's weights (ADR 0765); AM depth from exact squares and decimal
square roots, FM deviation from exact products and decimal angles (ADR 0767), PM deviation
from the same angles summed in decimal (ADR 0768). The expected values come from the definitions:
1 + mu*x and the FM phase in exact rational arithmetic (fractions), rounded once; the FM
remainder's cosine and sine, envelopes and angles in 60-digit decimal arithmetic, with pi to 60
digits written out below. The fs/4 FM tone and the PM quarter turns are checked by hand against
j, -1, -j, 1.

Run from the repo root: python vectors/generators/analog_modulation.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import math
import pathlib
import sys
from decimal import Decimal, localcontext
from fractions import Fraction

PI = Decimal("3.14159265358979323846264338327950288419716939937510582097494")
TOL = {"abs": 1e-14, "rel": 1e-13}
BIG = 1.7976931348623157e308
cases = []


def dec(q):
    return Decimal(q.numerator) / Decimal(q.denominator)


def cos_sin(theta):
    # theta in radians, |theta| <= 4; Taylor series to 60 digits
    with localcontext() as ctx:
        ctx.prec = 70
        c, s, term, k = Decimal(0), Decimal(0), Decimal(1), 0
        while True:
            if k % 4 == 0:
                c += term
            elif k % 4 == 1:
                s += term
            elif k % 4 == 2:
                c -= term
            else:
                s -= term
            k += 1
            term = term * theta / k
            if abs(term) < Decimal("1e-65"):
                break
    return float(c), float(s)


def atan(x):
    # |x| <= 1: halve the argument three times, then the series
    with localcontext() as ctx:
        ctx.prec = 70
        for _ in range(3):
            x = x / (1 + (1 + x * x).sqrt())
        total, term, k = Decimal(0), x, 0
        while abs(term) > Decimal("1e-68"):
            total += term / (2 * k + 1)
            term = -term * x * x
            k += 1
        return total * 8


def angle(im, re):
    # atan2 of exact rationals, in (-pi, pi], to 60 digits
    if re == 0 and im == 0:
        return Decimal(0)
    with localcontext() as ctx:
        ctx.prec = 70
        y, x = dec(im), dec(re)
        if abs(y) <= abs(x):
            a = atan(y / x)
            if x > 0:
                return a
            return a + PI if y >= 0 else a - PI
        a = PI / 2 - atan(x / y)
        return a if y > 0 else a - PI


def enc_c(zs):
    return {"re": [z[0] for z in zs], "im": [z[1] for z in zs]}


def add(cid, op, args, expected, why, tol=TOL):
    cases.append({"id": f"{op}.{cid}", "op": op, "args": args, "expected": expected, "tol": tol,
                  "source": why})


def err(cid, op, why, args):
    cases.append({"id": f"{op}.{cid}", "op": op, "args": args, "error": "invalid_argument",
                  "source": why})


# AM: 1 + mu x, and the envelope (|y| - 1)/mu

def am(x, mu):
    return [float(1 + Fraction(mu) * Fraction(v)) for v in x]


def am_env(zs, mu):
    with localcontext() as ctx:
        ctx.prec = 70
        return [float(((dec(Fraction(a)) ** 2 + dec(Fraction(b)) ** 2).sqrt() - 1)
                      / dec(Fraction(mu))) for a, b in zs]


MSG = [0.25, -0.5, 1.0, 0.75, -1.0, 0.1, 0.0, -0.3]
y = am(MSG, 0.5)
assert y[:5] == [1.125, 0.75, 1.5, 1.375, 0.5]
add("half", "am_modulate", {"message": MSG, "modulation_index": 0.5},
    {"re": y, "im": [0.0] * len(y)}, "1 + 0.5 x, exact for the dyadic samples, Q = 0")
add("overmodulated", "am_modulate", {"message": [1.0, -3.0, 2.5], "modulation_index": 0.8},
    {"re": am([1.0, -3.0, 2.5], 0.8), "im": [0.0] * 3},
    "mu = 0.8, x = -3: 1 + mu x = -1.4, allowed (overmodulation); fractions, rounded once")
add("empty", "am_modulate", {"message": [], "modulation_index": 1.0}, {"re": [], "im": []},
    "an empty message gives no samples")
add("tiny_index", "am_modulate", {"message": [1e300, -2e300], "modulation_index": 1e-300},
    {"re": am([1e300, -2e300], 1e-300), "im": [0.0, 0.0]},
    "mu x near 1 from a tiny index and a huge message; fractions, rounded once")
for name, mu, why in (("zero_index", 0.0, "modulation_index must be positive"),
                      ("negative_index", -0.5, "modulation_index must be positive"),
                      ("inf_index", "inf", "modulation_index must be finite"),
                      ("nan_index", "nan", "modulation_index must be finite")):
    err(name, "am_modulate", why, {"message": [0.5], "modulation_index": mu})
err("nan_message", "am_modulate", "message must be finite",
    {"message": [0.5, "nan"], "modulation_index": 0.5})
err("inf_message", "am_modulate", "message must be finite",
    {"message": ["-inf"], "modulation_index": 0.5})
err("past_the_doubles", "am_modulate", "1 + mu x = 1e310 is past the doubles",
    {"message": [1e10], "modulation_index": 1e300})

ROT = [(0.6, 0.8), (-0.28, 0.96), (0.0, -1.5), (1.25, 0.0), (-0.5, 0.0), (0.3, -0.4)]
add("rotated", "am_demodulate", {"samples": enc_c(ROT), "modulation_index": 0.5},
    am_env(ROT, 0.5),
    "envelopes 1, 1, 1.5, 1.25, 0.5, 0.5 (3-4-5 and 7-24-25 triangles) whatever the phase: "
    "(|y| - 1)/0.5 = 0, 0, 1, 0.5, -1, -1; decimal")
assert all(abs(a - b) < 1e-15 for a, b in zip(am_env(ROT, 0.5), [0, 0, 1, 0.5, -1, -1]))
add("real_samples", "am_demodulate",
    {"samples": [1.125, 0.75, 1.5, 0.0, -0.25], "modulation_index": 0.5},
    am_env([(v, 0.0) for v in [1.125, 0.75, 1.5, 0.0, -0.25]], 0.5),
    "real samples: |y| folds a negative sample (overmodulation is not undone); decimal")
add("general", "am_demodulate",
    {"samples": enc_c([(1.1, 0.3), (-0.7, 0.9), (0.2, -1.3)]), "modulation_index": 0.7},
    am_env([(1.1, 0.3), (-0.7, 0.9), (0.2, -1.3)], 0.7), "general envelopes; decimal")
HUGE = [(1e308, 1e308), (-1.5e308, 5e307)]
add("huge_samples", "am_demodulate", {"samples": enc_c(HUGE), "modulation_index": 1e10},
    am_env(HUGE, 1e10), "|y| near the largest double without overflow (hypot); decimal")
add("empty", "am_demodulate", {"samples": [], "modulation_index": 0.5}, [],
    "no samples, no message")
err("zero_index", "am_demodulate", "modulation_index must be positive",
    {"samples": [1.0], "modulation_index": 0.0})
err("nan_sample", "am_demodulate", "samples must be finite",
    {"samples": {"re": [1.0, 1.0], "im": [0.0, "nan"]}, "modulation_index": 0.5})
err("past_the_doubles", "am_demodulate", "(|y| - 1)/mu = 1e308/1e-10 is past the doubles",
    {"samples": [1e308], "modulation_index": 1e-10})


# FM: the phase S[n] r in cycles, reduced exactly; S and r exact here, the library rounds
# r = fd/fs once

def fm(x, fd, fs):
    out, s = [], Fraction(0)
    for v in x:
        s += Fraction(v)
        nu = s * Fraction(fd) / Fraction(fs)
        frac = nu - round(nu)
        out.append(cos_sin(2 * PI * dec(frac)))
    return out


z = fm([1.0, 1.0, 1.0, 1.0], 250.0, 1000.0)
assert all(abs(a - b) < 1e-15 and abs(c - d) < 1e-15
           for (a, c), (b, d) in zip(z, [(0, 1), (-1, 0), (0, -1), (1, 0)]))
add("quarter", "fm_modulate", {"message": [1.0, 1.0, 1.0, 1.0], "deviation": 250.0,
                               "sample_rate": 1000.0}, enc_c(z),
    "a constant 1 at fd = fs/4 is a tone at fs/4: j, -1, -j, 1 (sample 0 already carries x[0]); "
    "decimal")
FMSG = [0.25, -0.5, 1.0, 0.75, -1.0, 0.125, 0.0, -0.375, 2.0, 1.5]
add("general", "fm_modulate", {"message": FMSG, "deviation": 64.0, "sample_rate": 1024.0},
    enc_c(fm(FMSG, 64.0, 1024.0)),
    "fd/fs = 1/16 exactly, dyadic message: the running sums are exact; decimal cosine and sine")
add("decimal_rate", "fm_modulate", {"message": FMSG, "deviation": 300.0, "sample_rate": 8000.0},
    enc_c(fm(FMSG, 300.0, 8000.0)),
    "fd/fs = 3/80, which the library rounds once; decimal cosine and sine of the exact phase")
LONG = [1.0] * 40
add("wraps", "fm_modulate", {"message": LONG, "deviation": 0.375, "sample_rate": 1.0},
    enc_c(fm(LONG, 0.375, 1.0)),
    "the phase passes 15 cycles and is reduced by its exact remainder; decimal")
BIGSUM = [2.0 ** 60, 1.0, -(2.0 ** 60)]
add("large_phase", "fm_modulate", {"message": [2.0 ** 60, 2.0 ** 60], "deviation": 0.25,
                                   "sample_rate": 1.0},
    enc_c(fm([2.0 ** 60, 2.0 ** 60], 0.25, 1.0)),
    "a phase of 2^58 and 2^59 cycles: whole numbers, so the remainder is 0 and the samples 1")
add("empty", "fm_modulate", {"message": [], "deviation": 1.0, "sample_rate": 1.0},
    {"re": [], "im": []}, "no message, no samples")
for name, a, why in (
        ("zero_deviation", {"deviation": 0.0}, "deviation must be positive"),
        ("negative_deviation", {"deviation": -1.0}, "deviation must be positive"),
        ("zero_sample_rate", {"sample_rate": 0.0}, "sample_rate must be positive"),
        ("inf_sample_rate", {"sample_rate": "inf"}, "sample_rate must be finite"),
        ("rate_overflows", {"deviation": 1e308, "sample_rate": 1e-10},
         "deviation/sample_rate = 1e318 is past the doubles"),
        ("rate_underflows", {"deviation": 5e-324, "sample_rate": 10.0},
         "deviation/sample_rate rounds to 0"),
        ("nan_message", {"message": [1.0, "nan"]}, "message must be finite"),
        ("phase_past_the_doubles", {"message": [1e308, 1e308]},
         "the running sum 2e308 is past the doubles")):
    err(name, "fm_modulate", why, {"message": [1.0], "deviation": 100.0, "sample_rate": 1000.0,
                                   **a})


def fm_demod(zs, fd, fs):
    out, prev = [], (Fraction(1), Fraction(0))
    with localcontext() as ctx:
        ctx.prec = 70
        r = dec(Fraction(fd) / Fraction(fs))
        for a, b in zs:
            i, q = Fraction(a), Fraction(b)
            if (i, q) == (0, 0) or prev == (0, 0):
                theta = Decimal(0)
            else:
                theta = angle(q * prev[0] - i * prev[1], i * prev[0] + q * prev[1])
            out.append(float(theta / (2 * PI) / r))
            prev = (i, q)
    return out


TONE = [(0.0, 1.0), (-1.0, 0.0), (0.0, -1.0), (1.0, 0.0)]
d = fm_demod(TONE, 250.0, 1000.0)
assert d == [1.0, 1.0, 1.0, 1.0]
add("quarter", "fm_demodulate", {"samples": enc_c(TONE), "deviation": 250.0,
                                 "sample_rate": 1000.0}, d,
    "quarter turns each sample from y[-1] = 1 at fd = fs/4: 1, 1, 1, 1; decimal")
PH = [(0.6, 0.8), (-0.28, 0.96), (0.96, 0.28), (0.8, -0.6), (-1.0, 0.0), (0.0, -1.0)]
add("general", "fm_demodulate", {"samples": enc_c(PH), "deviation": 100.0,
                                 "sample_rate": 1000.0}, fm_demod(PH, 100.0, 1000.0),
    "angles between neighbouring unit samples over 2 pi and fd/fs; decimal atan2 of the exact "
    "products")
HALF = [(-1.0, 0.0), (1.0, 0.0), (-1.0, -0.0)]
add("half_turn", "fm_demodulate", {"samples": enc_c(HALF), "deviation": 1.0, "sample_rate": 2.0},
    fm_demod(HALF, 1.0, 2.0),
    "a half turn is +pi, never -pi (the product's -0 imaginary part taken as +0): 1, 1, 1")
assert fm_demod(HALF, 1.0, 2.0) == [1.0, 1.0, 1.0]
SC = [(3e300, 4e300), (-2.8e-310, 9.6e-310), (1e308, 0.0), (0.0, -1e-320), (1.5, 2.0)]
add("scaled", "fm_demodulate", {"samples": enc_c(SC), "deviation": 125.0, "sample_rate": 1000.0},
    fm_demod(SC, 125.0, 1000.0),
    "huge, subnormal and ordinary samples: only the angles matter, so each is scaled by a power "
    "of 2 first and no product overflows or underflows; decimal")
ZERO = [(0.6, 0.8), (0.0, 0.0), (0.0, 1.0), (-0.0, -0.0), (-1.0, 0.0)]
add("zero_sample", "fm_demodulate", {"samples": enc_c(ZERO), "deviation": 1.0,
                                     "sample_rate": 4.0}, fm_demod(ZERO, 1.0, 4.0),
    "theta = 0 where a sample or the one before it is 0 (signed zeros too)")
REAL = [1.0, -2.0, -0.5, 3.0, 3.0]
add("real_samples", "fm_demodulate", {"samples": REAL, "deviation": 1.0, "sample_rate": 2.0},
    fm_demod([(v, 0.0) for v in REAL], 1.0, 2.0),
    "real samples: half turns at each sign change (+1), none otherwise (0)")
add("empty", "fm_demodulate", {"samples": [], "deviation": 1.0, "sample_rate": 1.0}, [],
    "no samples, no message")
err("zero_deviation", "fm_demodulate", "deviation must be positive",
    {"samples": [1.0], "deviation": 0.0, "sample_rate": 1.0})
err("nan_sample_rate", "fm_demodulate", "sample_rate must be finite",
    {"samples": [1.0], "deviation": 1.0, "sample_rate": "nan"})
err("inf_sample", "fm_demodulate", "samples must be finite",
    {"samples": [1.0, "inf"], "deviation": 1.0, "sample_rate": 1.0})
err("past_the_doubles", "fm_demodulate",
    "fd/fs = 1e-310 (subnormal, positive); a quarter turn over it is past the doubles",
    {"samples": {"re": [0.0], "im": [1.0]}, "deviation": 1e-300, "sample_rate": 1e10})


# PM: e^{j k x} and the angle over k

def pm(x, k):
    with localcontext() as ctx:
        ctx.prec = 70
        out = []
        for v in x:
            phi = Fraction(k) * Fraction(v)
            n = round(dec(phi) / PI)  # bring the argument near 0 by a multiple of pi
            c, s = cos_sin(dec(phi) - n * PI)
            out.append((c, s) if n % 2 == 0 else (-c, -s))
        return out


q = pm([1.0, 2.0, -1.0, 0.0], math.pi / 2)
assert all(abs(a - b) < 1e-15 and abs(c - d) < 1e-15
           for (a, c), (b, d) in zip(q, [(0, 1), (-1, 0), (0, -1), (1, 0)]))
add("quarter_turns", "pm_modulate", {"message": [1.0, 2.0, -1.0, 0.0], "deviation": math.pi / 2},
    enc_c(q), "k = pi/2 (rounded): j, -1, -j, 1 to rounding; decimal")
add("general", "pm_modulate", {"message": FMSG, "deviation": 1.3}, enc_c(pm(FMSG, 1.3)),
    "e^{j 1.3 x}; decimal cosine and sine of the exact product")
add("large_phase", "pm_modulate", {"message": [1e6, -3e7], "deviation": 7.0},
    enc_c(pm([1e6, -3e7], 7.0)),
    "phases of 7e6 and -2.1e8 radians, reduced in decimal by a multiple of pi")
add("empty", "pm_modulate", {"message": [], "deviation": 1.0}, {"re": [], "im": []},
    "no message, no samples")
err("zero_deviation", "pm_modulate", "deviation must be positive",
    {"message": [1.0], "deviation": 0.0})
err("nan_message", "pm_modulate", "message must be finite",
    {"message": ["nan"], "deviation": 1.0})
err("phase_past_the_doubles", "pm_modulate", "k x = 1e310 is past the doubles",
    {"message": [1e10], "deviation": 1e300})


def pm_demod(zs, k):
    with localcontext() as ctx:
        ctx.prec = 70
        return [float(angle(Fraction(b), Fraction(a)) / dec(Fraction(k))) for a, b in zs]


add("general", "pm_demodulate", {"samples": enc_c(PH), "deviation": 2.0}, pm_demod(PH, 2.0),
    "the angle of each sample over k = 2; decimal atan2")
SIGNS = [(-1.0, 0.0), (-1.0, -0.0), (0.0, 0.0), (-0.0, 0.0), (-0.0, -0.0), (0.0, -2.0)]
add("signed_zeros", "pm_demodulate", {"samples": enc_c(SIGNS), "deviation": 1.0},
    pm_demod(SIGNS, 1.0),
    "-1 with Q = +0 or -0 is +pi; a sample of 0, signed or not, is 0; -2j is -pi/2")
add("scaled", "pm_demodulate", {"samples": enc_c(SC), "deviation": 0.5}, pm_demod(SC, 0.5),
    "huge and subnormal samples: atan2 needs no scaling; decimal")
add("empty", "pm_demodulate", {"samples": [], "deviation": 1.0}, [], "no samples, no message")
err("negative_deviation", "pm_demodulate", "deviation must be positive",
    {"samples": [1.0], "deviation": -1.0})
err("nan_sample", "pm_demodulate", "samples must be finite",
    {"samples": [1.0, "nan"], "deviation": 1.0})
err("past_the_doubles", "pm_demodulate", "pi/2 over k = 1e-310 is past the doubles",
    {"samples": {"re": [0.0], "im": [1.0]}, "deviation": 1e-310})


# SSB (ADR 0765): the analytic signal by a 60-digit decimal DFT with Marple's weights

def analytic(x):
    n = len(x)
    with localcontext() as ctx:
        ctx.prec = 70
        # e^{-j 2 pi m / n} for m in (-n/2, n/2], so the series argument stays small
        tw = [twiddle(m, n) for m in range(n)]
        xs = [dec(Fraction(v)) for v in x]
        spec = []
        for k in range(n):
            re = sum(xs[m] * tw[(k * m) % n][0] for m in range(n))
            im = sum(xs[m] * tw[(k * m) % n][1] for m in range(n))
            w = 1 if k == 0 or 2 * k == n else (2 if 2 * k < n else 0)
            spec.append((re * w, im * w))
        out = []
        for m in range(n):
            re = sum(spec[k][0] * tw[(k * m) % n][0] + spec[k][1] * tw[(k * m) % n][1]
                     for k in range(n)) / n
            im = sum(spec[k][1] * tw[(k * m) % n][0] - spec[k][0] * tw[(k * m) % n][1]
                     for k in range(n)) / n
            out.append((re, im))
        return out


def dcos_sin(theta):
    # cos and sin of a decimal angle, |theta| <= pi, by the Taylor series, left in decimal
    with localcontext() as ctx:
        ctx.prec = 70
        c, s, term, k = Decimal(0), Decimal(0), Decimal(1), 0
        while abs(term) >= Decimal("1e-68"):
            if k % 4 == 0:
                c += term
            elif k % 4 == 1:
                s += term
            elif k % 4 == 2:
                c -= term
            else:
                s -= term
            k += 1
            term = term * theta / k
        return c, s


def twiddle(m, n):
    # e^{-j 2 pi m/n}, the angle taken in (-pi, pi]
    mm = m if 2 * m <= n else m - n
    with localcontext() as ctx:
        ctx.prec = 70
        return dcos_sin(-2 * PI * mm / n)


def exact(v):
    # the 70-digit sums leave residues near 1e-68 where the exact value is 0
    return 0.0 if abs(v) < Decimal("1e-50") else float(v)


def ssb(x, sideband):
    z = analytic(x)
    sign = 1 if sideband == "upper" else -1
    return {"re": [exact(a) for a, _ in z], "im": [exact(sign * b) for _, b in z]}


def ssb_add(cid, x, why, sideband=None):
    args = {"message": x}
    if sideband is not None:
        args["sideband"] = sideband
    add(cid, "ssb_modulate", args, ssb(x, sideband or "upper"), why)


N16 = range(16)
COS3 = [math.cos(2 * math.pi * 3 * m / 16) for m in N16]
up = ssb(COS3, "upper")
assert all(abs(a - math.cos(2 * math.pi * 3 * m / 16)) < 1e-15
           and abs(b - math.sin(2 * math.pi * 3 * m / 16)) < 1e-14
           for m, a, b in zip(N16, up["re"], up["im"]))
ssb_add("tone_upper", COS3, "cos at 3 cycles in 16: the upper sideband is e^{+j theta}; decimal "
        "DFT with Marple's weights", sideband="upper")
ssb_add("tone_lower", COS3, "the lower sideband of the same tone is e^{-j theta}: the conjugate",
        sideband="lower")
ssb_add("default_upper", COS3, "sideband omitted: upper")
SIN5 = [math.sin(2 * math.pi * 5 * m / 16) for m in N16]
up = ssb(SIN5, "upper")
assert all(abs(b + math.cos(2 * math.pi * 5 * m / 16)) < 1e-14 for m, b in zip(N16, up["im"]))
ssb_add("sine", SIN5, "sin at 5 cycles in 16: -j e^{j theta}, its Hilbert part -cos; decimal")
DCNY = [1.5 + (-1) ** m * 0.25 for m in range(8)]
assert ssb(DCNY, "upper")["im"] == [0.0] * 8
ssb_add("dc_and_half_rate", DCNY, "DC and fs/2 have weight 1 and no Hilbert part: the samples "
        "come back with Q = 0")
GEN = [0.25, -1.5, 2.0, 0.75, -0.5, 1.25, 3.0, -2.25, 0.125, 1.0]
ssb_add("general", GEN, "a general message of 10; decimal DFT", sideband="lower")
ssb_add("odd_length", GEN[:7], "7 samples: no half-rate bin; decimal DFT")
UNIT = ssb([1.0, 1.0, 1.0, -1.0], "upper")
assert UNIT == {"re": [1.0, 1.0, 1.0, -1.0], "im": [-1.0, 0.0, 1.0, 0.0]}
add("largest_double", "ssb_modulate", {"message": [BIG, BIG, BIG, -BIG]},
    {k: [BIG * v for v in vs] for k, vs in UNIT.items()},
    "BIG(1, 1, 1, -1), BIG the largest double: the upper sideband BIG(1 - j, 1, 1 + j, -1) "
    "(decimal DFT of (1, 1, 1, -1), times BIG), its real part the message exactly (ADR 0975)")
add("empty", "ssb_modulate", {"message": []}, {"re": [], "im": []},
    "an empty message gives no samples (analytic_signal itself refuses one)")
SQ = [0.9 * BIG if (m // 32) % 2 == 0 else -0.9 * BIG for m in range(64)]
assert max(abs(b) for _, b in analytic([v / BIG for v in SQ])) * Decimal(BIG) > Decimal(BIG)
err("hilbert_past_the_doubles", "ssb_modulate",
    "a square wave of 0.9 BIG, 64 samples: its Hilbert part peaks near (2/pi) ln 32 times 0.9 "
    "BIG, past the doubles (checked in decimal)", {"message": SQ})
err("unknown_sideband", "ssb_modulate", "sideband must be upper or lower",
    {"message": [1.0], "sideband": "middle"})
err("nan_message", "ssb_modulate", "message must be finite", {"message": [1.0, "nan"]})

ROT4 = [(0.6, 0.8), (-0.28, 0.96), (0.0, -1.5), (1.25, 0.0)]


def ssb_demod(zs, phase):
    with localcontext() as ctx:
        ctx.prec = 70
        c, s = twiddle_angle(Fraction(phase))
        return [float(dec(Fraction(a)) * c + dec(Fraction(b)) * s) for a, b in zs]


def twiddle_angle(phi):
    # cos and sin of a rational angle in radians, reduced by a multiple of pi in decimal
    with localcontext() as ctx:
        ctx.prec = 70
        n = round(dec(phi) / PI)
        c, s = dcos_sin(dec(phi) - n * PI)
        return (c, s) if n % 2 == 0 else (-c, -s)


add("zero_phase", "ssb_demodulate", {"samples": enc_c(ROT4)}, [0.6, -0.28, 0.0, 1.25],
    "phase omitted: the real parts")
add("phase", "ssb_demodulate", {"samples": enc_c(ROT4), "phase": 0.9},
    ssb_demod(ROT4, 0.9), "I cos 0.9 + Q sin 0.9; decimal")
add("negative_phase", "ssb_demodulate", {"samples": enc_c(ROT4), "phase": -2.5},
    ssb_demod(ROT4, -2.5), "I cos(-2.5) + Q sin(-2.5); decimal")
add("real_samples", "ssb_demodulate", {"samples": [1.0, -2.0, 0.5], "phase": 0.3},
    ssb_demod([(1.0, 0.0), (-2.0, 0.0), (0.5, 0.0)], 0.3), "real samples: I cos 0.3; decimal")
add("empty", "ssb_demodulate", {"samples": [], "phase": 1.0}, [], "no samples, no message")
err("nan_phase", "ssb_demodulate", "phase must be finite", {"samples": [1.0], "phase": "nan"})
err("inf_sample", "ssb_demodulate", "samples must be finite",
    {"samples": {"re": [1.0], "im": ["inf"]}})
err("past_the_doubles", "ssb_demodulate",
    "BIG (cos + sin) at pi/4 is sqrt(2) BIG, past the doubles",
    {"samples": {"re": [BIG], "im": [BIG]}, "phase": math.pi / 4})


# AM depth and FM deviation (ADR 0767): envelopes from exact squares, angles from exact products

def env(z):
    with localcontext() as ctx:
        ctx.prec = 70
        a, b = Fraction(z[0]), Fraction(z[1])
        return dec(a * a + b * b).sqrt()


def depth(zs):
    es = [env(z) for z in zs]
    with localcontext() as ctx:
        ctx.prec = 70
        return float((max(es) - min(es)) / (max(es) + min(es)))


def deviation(zs, fs):
    cs = []
    with localcontext() as ctx:
        ctx.prec = 70
        for (a0, b0), (a1, b1) in zip(zs, zs[1:]):
            pi, pq, i, q = Fraction(a0), Fraction(b0), Fraction(a1), Fraction(b1)
            cs.append(angle(q * pi - i * pq, i * pi + q * pq) / (2 * PI))
        return float(dec(Fraction(fs)) * (max(cs) - min(cs)) / 2)


def depth_add(cid, zs, why):
    add(cid, "am_depth", {"samples": enc_c(zs)}, depth(zs), why)


assert depth([(1.5, 0.0), (1.0, 0.0), (0.5, 0.0), (1.0, 0.0)]) == 0.5
depth_add("am_tone", [(1.5, 0.0), (1.0, 0.0), (0.5, 0.0), (1.0, 0.0)],
          "envelope 1.5 to 0.5: (1.5 - 0.5)/(1.5 + 0.5) = 1/2 by hand")
add("real_samples", "am_depth", {"samples": [-2.0, -1.0, -1.5]}, 1 / 3,
    "real samples, envelope 2 to 1: 1/3 by hand")
depth_add("rotated", [(0.9, 1.2), (0.3, -0.4), (-0.6, 0.8), (0.0, -1.0)],
          "complex samples, envelopes near 1.5, 0.5, 1, 1: near 1/2; exact squares, 60-digit "
          "decimal square roots")
add("constant", "am_depth", {"samples": enc_c([(1.0, 0.0), (0.0, -1.0), (-1.0, 0.0)])}, 0.0,
    "a constant envelope: 0")
add("reaches_zero", "am_depth", {"samples": [2.0, 0.0, -1.0]}, 1.0,
    "the envelope reaches 0: 1")
add("one_sample", "am_depth", {"samples": [3.0]}, 0.0, "one sample: max = min, 0")
depth_add("huge", [(BIG, BIG), (BIG / 2, 0.0)],
          "envelopes sqrt(2) BIG and BIG/2: the first is past the doubles unless scaled; "
          "(sqrt 2 - 1/2)/(sqrt 2 + 1/2) in decimal")
add("subnormal", "am_depth", {"samples": [3 * 5e-324, 5e-324, 2 * 5e-324]}, 0.5,
    "subnormal samples 3, 1 and 2 times 2^-1074: (3 - 1)/(3 + 1) = 1/2 exactly by hand")
err("empty", "am_depth", "no samples, no envelope", {"samples": []})
err("all_zero", "am_depth", "an all-zero envelope gives 0/0", {"samples": [0.0, 0.0]})
err("nan_sample", "am_depth", "samples must be finite", {"samples": [1.0, "nan"]})
err("inf_sample", "am_depth", "samples must be finite", {"samples": {"re": [1.0], "im": ["inf"]}})

QT = [(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0), (1.0, 0.0)]
assert deviation(QT, 1000.0) == 0.0
add("steady_tone", "fm_deviation", {"samples": enc_c(QT), "sample_rate": 1000.0}, 0.0,
    "a steady tone at fs/4: every angle a quarter turn, no spread, 0 by hand")
add("half_turn", "fm_deviation",
    {"samples": enc_c([(1.0, 0.0), (-1.0, 0.0), (-1.0, -0.0)]), "sample_rate": 8.0}, 2.0,
    "a half turn (+1/2 cycle, -0 counted as +0) then none: 8 (1/2 - 0)/2 = 2 by hand")
dv = deviation(PH, 48000.0)
add("general", "fm_deviation", {"samples": enc_c(PH), "sample_rate": 48000.0}, dv,
    "angles between neighbours of 6 unit samples, exact products, 60-digit decimal atan2")
SC = [(math.ldexp(a, 600), math.ldexp(b, 600)) for a, b in PH[:3]] + [
    (math.ldexp(a, -600), math.ldexp(b, -600)) for a, b in PH[3:]]
add("amplitude_free", "fm_deviation", {"samples": enc_c(SC), "sample_rate": 48000.0},
    deviation(SC, 48000.0), "the same samples scaled by 2^600 and 2^-600: the angles only; "
    "decimal")
add("two_samples", "fm_deviation", {"samples": enc_c(PH[:2]), "sample_rate": 1.0}, 0.0,
    "one angle, no spread: 0")
add("huge_rate", "fm_deviation",
    {"samples": enc_c([(1.0, 0.0), (-1.0, 0.0), (-1.0, 0.0)]), "sample_rate": BIG}, BIG / 4,
    "the largest sample rate, spread 1/2 cycle: BIG/4 exactly")
NZ = [(1.0, -0.0), (-1.0, -0.0), (1.0, 0.0)]
assert deviation(NZ, 2.0) == 0.0
add("signed_zero", "fm_deviation", {"samples": enc_c(NZ), "sample_rate": 2.0}, 0.0,
    "from (1, -0) to (-1, -0) the product's imaginary part is -0, counted as +0: both angles "
    "+1/2 cycle, no spread, 0 (with -0 kept, -1/2 and +1/2 would give fs/2)")
D = 5e-324
SUB = [(3 * D, D), (0.6, 0.8), (-0.28, 0.96)]
add("subnormal_first", "fm_deviation", {"samples": enc_c(SUB), "sample_rate": 1000.0},
    deviation(SUB, 1000.0), "a subnormal first sample: unscaled, its products with (0.6, 0.8) "
    "would round to whole multiples of 2^-1074; decimal")
err("one_sample", "fm_deviation", "one sample has no angle", {"samples": [1.0], "sample_rate": 1.0})
err("zero_sample", "fm_deviation", "a zero sample has no angle",
    {"samples": [1.0, 0.0, 1.0], "sample_rate": 1.0})
err("zero_rate", "fm_deviation", "sample_rate must be positive",
    {"samples": [1.0, 1.0], "sample_rate": 0.0})
err("nan_rate", "fm_deviation", "sample_rate must be finite",
    {"samples": [1.0, 1.0], "sample_rate": "nan"})
err("inf_sample", "fm_deviation", "samples must be finite",
    {"samples": {"re": [1.0, "inf"], "im": [0.0, 0.0]}, "sample_rate": 1.0})


# PM deviation (ADR 0768): the phase as the exact sum of decimal angles


def pm_dev(zs):
    with localcontext() as ctx:
        ctx.prec = 70
        p, ps = Decimal(0), [Decimal(0)]
        for (a0, b0), (a1, b1) in zip(zs, zs[1:]):
            pi, pq, i, q = Fraction(a0), Fraction(b0), Fraction(a1), Fraction(b1)
            p += angle(q * pi - i * pq, i * pi + q * pq)
            ps.append(p)
        return float((max(ps) - min(ps)) / 2)


SW = [(1.0, 0.0), (0.0, 1.0), (1.0, 0.0), (0.0, -1.0), (1.0, 0.0)]
assert pm_dev(SW) == math.pi / 2 and pm_dev(QT) == math.pi
add("swing", "pm_deviation", {"samples": enc_c(SW)}, math.pi / 2,
    "phase 0, pi/2, 0, -pi/2, 0: pi/2 by hand")
add("steady_tone", "pm_deviation", {"samples": enc_c(QT)}, math.pi,
    "a tone at fs/4 is a phase ramp 0 to 2 pi: pi by hand (a carrier offset must be removed first)")
add("signed_zero", "pm_deviation", {"samples": enc_c(NZ)}, math.pi,
    "both steps a half turn, -0 counted as +0: phase 0, pi, 2 pi, so pi (with -0 kept, -pi then "
    "+pi would give pi/2)")
add("general", "pm_deviation", {"samples": enc_c(PH)}, pm_dev(PH),
    "6 unit samples: exact products, 60-digit decimal atan2, the angles summed in decimal")
add("amplitude_free", "pm_deviation", {"samples": enc_c(SC)}, pm_dev(SC),
    "the same samples scaled by 2^600 and 2^-600: the angles only; decimal")
add("subnormal_first", "pm_deviation", {"samples": enc_c(SUB)}, pm_dev(SUB),
    "a subnormal first sample, scaled before its products; decimal")
add("one_sample", "pm_deviation", {"samples": enc_c([(0.0, -2.0)])}, 0.0,
    "one sample: no angles, the phase 0 alone, 0")
add("real_samples", "pm_deviation", {"samples": [1.0, -1.0, 1.0, 1.0]}, math.pi,
    "real samples 1, -1, 1, 1: half turns +pi, +pi, then 0; phase 0, pi, 2 pi, 2 pi: pi by hand")
err("empty", "pm_deviation", "no samples, no phase", {"samples": []})
err("zero_sample", "pm_deviation", "a zero sample has no angle", {"samples": [1.0, 0.0]})
err("nan_sample", "pm_deviation", "samples must be finite", {"samples": [1.0, "nan"]})
err("inf_sample", "pm_deviation", "samples must be finite",
    {"samples": {"re": [1.0], "im": ["inf"]}})


doc = {
    "schema": 1,
    "suite": "analog_modulation",
    "description": "AM with carrier, FM, PM and single-sideband AM at complex baseband, their "
                   "demodulators, AM depth, FM deviation and PM deviation (conventions: Analog "
                   "modulation; ADRs 0764, 0765, 0767 and 0768).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "analog_modulation.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/analog_modulation.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
