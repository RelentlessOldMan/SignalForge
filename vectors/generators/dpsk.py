"""Writes vectors/cases/dpsk.json, stdlib only.

Differential BPSK, QPSK, pi/4-QPSK and 8-PSK, and the DBPSK and DQPSK error rates
(conventions: Differential PSK, DBPSK BER theory, DQPSK BER theory; ADR 0770 to 0774). The
modulators' expected symbols come from counting quarter turns in integers: DBPSK adds 2 per 1
bit, DQPSK adds the Gray step 00 -> 0, 01 -> 1, 11 -> 2, 10 -> 3, and the symbol is j to that
count. The detectors'
expected bits come from z = y[n] conj(y[n-1]) taken in exact rational arithmetic (fractions):
scaling each sample by a positive power of 2 changes neither the signs of Re z and Im z nor
which of |Re z| and |Im z| is larger, so the exact unscaled product decides as the convention
does. Every case below either decides with a wide margin or ties exactly. The DBPSK bit error
rate 0.5 exp(-Eb/N0) (Proakis) is taken in 60-digit decimal arithmetic and rounded once.
pi/4-DQPSK and D8PSK count eighth turns the same way; D8PSK detection takes the direction of
largest projection in 60-digit decimal, and the DQPSK error rate comes from Marcum's Q as a
series (see each section).

Run from the repo root: python vectors/generators/dpsk.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import math
import pathlib
import sys
from decimal import Decimal, getcontext
from fractions import Fraction

TINY = 5e-324
BIG = 1.7976931348623157e308
GRAY_STEP = {(0, 0): 0, (0, 1): 1, (1, 1): 2, (1, 0): 3}
STEP_PAIR = {v: k for k, v in GRAY_STEP.items()}
TURN = [(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0)]
cases = []


def add(cid, op, args, expected, why):
    cases.append({"id": f"{op}.{cid}", "op": op, "args": args, "expected": expected,
                  "source": why})


def err(cid, op, why, args):
    cases.append({"id": f"{op}.{cid}", "op": op, "args": args, "error": "invalid_argument",
                  "source": why})


def enc_c(zs):
    return {"re": [z[0] for z in zs], "im": [z[1] for z in zs]}


def dbpsk(bits):
    p, out = 0, [TURN[0]]
    for b in bits:
        p = (p + 2 * b) % 4
        out.append(TURN[p])
    return enc_c(out)


def dqpsk(bits):
    p, out = 0, [TURN[0]]
    for n in range(0, len(bits), 2):
        p = (p + GRAY_STEP[(bits[n], bits[n + 1])]) % 4
        out.append(TURN[p])
    return enc_c(out)


def products(zs):
    out = []
    for (a0, b0), (a1, b1) in zip(zs, zs[1:]):
        i0, q0, i1, q1 = Fraction(a0), Fraction(b0), Fraction(a1), Fraction(b1)
        out.append((i1 * i0 + q1 * q0, q1 * i0 - i1 * q0))
    return out


def dbpsk_bits(zs):
    return [1 if re < 0 else 0 for re, _ in products(zs)]


def dqpsk_bits(zs):
    out = []
    for re, im in products(zs):
        k = (0 if re >= 0 else 2) if abs(re) >= abs(im) else (1 if im > 0 else 3)
        out.extend(STEP_PAIR[k])
    return out


# modulators
add("reference_only", "dbpsk_modulate", {"bits": []}, dbpsk([]), "no bits: the reference 1 alone")
add("stream", "dbpsk_modulate", {"bits": [1, 0, 1, 1, 0]}, dbpsk([1, 0, 1, 1, 0]),
    "a 1 flips the sign, a 0 keeps it: 1, -1, -1, 1, -1, -1 by hand")
assert dbpsk([1, 0, 1, 1, 0])["re"] == [1.0, -1.0, -1.0, 1.0, -1.0, -1.0]
err("bit_2", "dbpsk_modulate", "bits must be 0 or 1", {"bits": [0, 2]})
add("reference_only", "dqpsk_modulate", {"bits": []}, dqpsk([]), "no bits: the reference 1 alone")
add("each_step", "dqpsk_modulate", {"bits": [0, 0, 0, 1, 1, 1, 1, 0]},
    dqpsk([0, 0, 0, 1, 1, 1, 1, 0]),
    "steps 0, 1, 2, 3 quarter turns: 1, 1, j, -j, -1 by hand")
assert dqpsk([0, 0, 0, 1, 1, 1, 1, 0]) == enc_c([(1.0, 0.0), (1.0, 0.0), (0.0, 1.0),
                                                 (0.0, -1.0), (-1.0, 0.0)])
SEQ = [1, 1, 1, 1, 0, 1, 1, 0, 0, 1, 0, 1]
add("wraps", "dqpsk_modulate", {"bits": SEQ}, dqpsk(SEQ),
    "half turns twice, then 1, 3, 1, 1 quarter turns, counted modulo 4")
err("odd", "dqpsk_modulate", "DQPSK needs an even number of bits", {"bits": [0, 1, 1]})
err("bit_2", "dqpsk_modulate", "bits must be 0 or 1", {"bits": [0, 2]})

# DBPSK detection
R = [(1.0, 0.0), (-1.0, 0.0), (-1.0, 0.0), (1.0, 0.0), (-1.0, 0.0), (-1.0, 0.0)]
add("round_trip", "dbpsk_demodulate", {"symbols": enc_c(R)}, [1, 0, 1, 1, 0],
    "the modulator's own symbols for 1, 0, 1, 1, 0")
assert dbpsk_bits(R) == [1, 0, 1, 1, 0]
P = [(0.6, 0.8), (-0.8, 0.6), (-0.9, -0.2), (0.1, -2.0), (3.0, 0.5)]
add("phase_free", "dbpsk_demodulate", {"symbols": enc_c(P)}, dbpsk_bits(P),
    "the sign of Re(y[n] conj(y[n-1])) in exact fractions; no carrier phase needed")
W = [(1e300, -1e300), (-3e299, 2e300), (TINY, 0.0), (-3 * TINY, TINY), (1e-310, 4e-310)]
add("extremes", "dbpsk_demodulate", {"symbols": enc_c(W)}, dbpsk_bits(W),
    "products of 1e300 and of subnormals, past or under the doubles unscaled, in exact fractions")
Z = [(1.0, 0.0), (0.0, 0.0), (-1.0, 0.0), (-0.0, -0.0)]
add("zeros", "dbpsk_demodulate", {"symbols": enc_c(Z)}, [0, 0, 0],
    "a zero sample makes both products 0: bit 0 whatever the zeros' signs")
add("reference_only", "dbpsk_demodulate", {"symbols": [2.5]}, [], "one symbol, no bits")
err("empty", "dbpsk_demodulate", "symbols must not be empty", {"symbols": []})
err("nan", "dbpsk_demodulate", "symbols must be finite", {"symbols": [1.0, "nan"]})
err("inf", "dbpsk_demodulate", "symbols must be finite",
    {"symbols": {"re": [1.0, 1.0], "im": [0.0, "inf"]}})

# DQPSK detection
Q = dqpsk(SEQ)
add("round_trip", "dqpsk_demodulate", {"symbols": Q}, SEQ, "the modulator's own symbols")
QZ = list(zip(Q["re"], Q["im"]))
assert dqpsk_bits(QZ) == SEQ
ROT = [(0.6 * a - 0.8 * b, 0.8 * a + 0.6 * b) for a, b in QZ]
add("rotated", "dqpsk_demodulate", {"symbols": enc_c(ROT)}, dqpsk_bits(ROT),
    "the round trip turned by a constant phase of about 53 degrees: the same steps, "
    "decided in exact fractions")
assert dqpsk_bits(ROT) == SEQ
T = [(1.0, 0.0), (1.0, 1.0), (0.0, 2.0), (-1.0, 1.0), (-1.0, -1.0), (1.0, -1.0)]
add("ties", "dqpsk_demodulate", {"symbols": enc_c(T)}, dqpsk_bits(T),
    "steps of exactly +-45 and 90 degrees: a tie |re| = |im| decides the lower step")
assert dqpsk_bits(T) == [0, 0, 0, 0, 0, 0, 0, 1, 0, 1]
D = [(1.0, 0.0), (0.4, 1.0), (-1.0, 0.3), (0.2, -1.0), (1.0, 0.1), (1.0, 0.1)]
add("near_axes", "dqpsk_demodulate", {"symbols": enc_c(D)}, dqpsk_bits(D),
    "steps a little off the quarter turns, decided in exact fractions")
X = [(1e300, 1e300), (-1e300, 3e299), (TINY, 2 * TINY), (-1e-310, -0.0), (1.0, -1e-300)]
add("extremes", "dqpsk_demodulate", {"symbols": enc_c(X)}, dqpsk_bits(X),
    "products of 1e300 and of subnormals in exact fractions")
add("zeros", "dqpsk_demodulate", {"symbols": enc_c([(1.0, 1.0), (-0.0, 0.0), (0.0, -1.0)])},
    [0, 0, 0, 0], "a zero sample makes both products 0: a tie, step 0, bits 00")
add("reference_only", "dqpsk_demodulate", {"symbols": enc_c([(0.0, -1.0)])}, [],
    "one symbol, no bits")
err("empty", "dqpsk_demodulate", "symbols must not be empty", {"symbols": []})
err("nan", "dqpsk_demodulate", "symbols must be finite",
    {"symbols": {"re": [1.0, "nan"], "im": [0.0, 0.0]}})

# pi/4-DQPSK: odd eighth-turn steps, the diagonal parts sqrt(1/2) correctly rounded
H = 0.7071067811865476
assert abs(Fraction(H) ** 2 - Fraction(1, 2)) < Fraction(1, 2**53)  # within half an ulp of sqrt(1/2)
EIGHTH = [(1.0, 0.0), (H, H), (0.0, 1.0), (-H, H), (-1.0, 0.0), (-H, -H), (0.0, -1.0), (H, -H)]
PI4_STEP = {(0, 0): 1, (0, 1): 3, (1, 1): 5, (1, 0): 7}


def pi4(bits):
    p, out = 0, [EIGHTH[0]]
    for n in range(0, len(bits), 2):
        p = (p + PI4_STEP[(bits[n], bits[n + 1])]) % 8
        out.append(EIGHTH[p])
    return enc_c(out)


def pi4_bits(zs):
    out = []
    for re, im in products(zs):
        out.extend((1 if im < 0 else 0, 1 if re < 0 else 0))
    return out


add("reference_only", "pi4_dqpsk_modulate", {"bits": []}, pi4([]), "no bits: the reference 1 alone")
add("each_step", "pi4_dqpsk_modulate", {"bits": [0, 0, 0, 1, 1, 1, 1, 0]},
    pi4([0, 0, 0, 1, 1, 1, 1, 0]),
    "steps +1, +3, -3, -1 eighth turns: 1, (h, h), -1, (h, h), 1 by hand, h = sqrt(1/2)")
assert pi4([0, 0, 0, 1, 1, 1, 1, 0]) == enc_c([(1.0, 0.0), (H, H), (-1.0, 0.0), (H, H), (1.0, 0.0)])
add("wraps", "pi4_dqpsk_modulate", {"bits": SEQ}, pi4(SEQ),
    "steps counted in eighth turns modulo 8; axis and diagonal points alternate")
err("odd", "pi4_dqpsk_modulate", "an even number of bits", {"bits": [1]})
err("bit_2", "pi4_dqpsk_modulate", "bits must be 0 or 1", {"bits": [2, 0]})
P4 = pi4(SEQ)
add("round_trip", "pi4_dqpsk_demodulate", {"symbols": P4}, SEQ, "the modulator's own symbols")
P4Z = list(zip(P4["re"], P4["im"]))
assert pi4_bits(P4Z) == SEQ
ROT4 = [(-0.28 * a - 0.96 * b, 0.96 * a - 0.28 * b) for a, b in P4Z]
add("rotated", "pi4_dqpsk_demodulate", {"symbols": enc_c(ROT4)}, pi4_bits(ROT4),
    "the round trip turned by a constant phase of about 106 degrees, decided in exact fractions")
assert pi4_bits(ROT4) == SEQ
A = [(1.0, 0.0), (2.0, 0.0), (0.0, 3.0), (0.0, -1.0), (0.5, 0.0)]
add("axes", "pi4_dqpsk_demodulate", {"symbols": enc_c(A)}, pi4_bits(A),
    "steps of exactly 0, +90, 180 and +90 degrees: a zero part gives bit 0")
assert pi4_bits(A) == [0, 0, 0, 0, 0, 1, 0, 0]
X4 = [(1e300, 1e300), (-1e300, 3e299), (TINY, 2 * TINY), (-1e-310, -0.0), (1.0, -1e-300)]
add("extremes", "pi4_dqpsk_demodulate", {"symbols": enc_c(X4)}, pi4_bits(X4),
    "products of 1e300 and of subnormals in exact fractions")
add("zeros", "pi4_dqpsk_demodulate", {"symbols": enc_c([(1.0, 1.0), (-0.0, -0.0), (0.0, -1.0)])},
    [0, 0, 0, 0], "a zero sample makes both products 0: bits 00 whatever the zeros' signs")
add("reference_only", "pi4_dqpsk_demodulate", {"symbols": [1.0]}, [], "one symbol, no bits")
err("empty", "pi4_dqpsk_demodulate", "symbols must not be empty", {"symbols": []})
err("inf", "pi4_dqpsk_demodulate", "symbols must be finite", {"symbols": [1.0, "-inf"]})

# D8PSK: Gray labels to eighth-turn steps, p ^ (p >> 1) = m; detection by the direction of
# largest projection x cos + y sin, in 60-digit decimal on the exact products, never near a tie
D8_LABEL = [0, 1, 3, 2, 6, 7, 5, 4]  # step p to its label m, the 8-PSK table by hand


def d8(bits):
    p, out = 0, [EIGHTH[0]]
    for n in range(0, len(bits), 3):
        m = 4 * bits[n] + 2 * bits[n + 1] + bits[n + 2]
        p = (p + D8_LABEL.index(m)) % 8
        out.append(EIGHTH[p])
    return enc_c(out)


def d8_bits(zs):
    getcontext().prec = 60
    h = Decimal(2).sqrt() / 2
    dirs = [(1, 0), (h, h), (0, 1), (-h, h), (-1, 0), (-h, -h), (0, -1), (h, -h)]
    out = []
    for re, im in products(zs):
        x = Decimal(re.numerator) / Decimal(re.denominator)
        y = Decimal(im.numerator) / Decimal(im.denominator)
        if x == 0 and y == 0:
            p = 0
        else:
            proj = sorted(((x * c + y * s), k) for k, (c, s) in enumerate(dirs))
            assert proj[-1][0] - proj[-2][0] > Decimal("1e-6") * (abs(x) + abs(y)), (re, im)
            p = proj[-1][1]
        m = D8_LABEL[p]
        out.extend(((m >> 2) & 1, (m >> 1) & 1, m & 1))
    return out


add("reference_only", "d8psk_modulate", {"bits": []}, d8([]), "no bits: the reference 1 alone")
ALL8 = [b for m in (0, 1, 3, 2, 6, 7, 5, 4) for b in ((m >> 2) & 1, (m >> 1) & 1, m & 1)]
add("each_label", "d8psk_modulate", {"bits": ALL8}, d8(ALL8),
    "steps 0 to 7 eighth turns in order: phases 0, 0, 1, 3, 6, 2, 7, 5, 4 by hand")
assert d8(ALL8) == enc_c([EIGHTH[p] for p in (0, 0, 1, 3, 6, 2, 7, 5, 4)])
add("wraps", "d8psk_modulate", {"bits": SEQ}, d8(SEQ),
    "labels 111, 101, 100, 101: steps 5, 6, 7, 6, counted modulo 8")
err("count", "d8psk_modulate", "D8PSK needs a multiple of 3 bits", {"bits": [1, 0]})
err("bit_2", "d8psk_modulate", "bits must be 0 or 1", {"bits": [0, 2, 0]})
err("bit_2_last", "d8psk_modulate", "bits must be 0 or 1", {"bits": [0, 0, 2]})
D8 = d8(ALL8 + SEQ)
D8Z = list(zip(D8["re"], D8["im"]))
add("round_trip", "d8psk_demodulate", {"symbols": D8}, ALL8 + SEQ, "the modulator's own symbols")
assert d8_bits(D8Z) == ALL8 + SEQ
ROT8 = [(-0.28 * a - 0.96 * b, 0.96 * a - 0.28 * b) for a, b in D8Z]
add("rotated", "d8psk_demodulate", {"symbols": enc_c(ROT8)}, d8_bits(ROT8),
    "the round trip turned by a constant phase of about 106 degrees")
assert d8_bits(ROT8) == ALL8 + SEQ
NOISY = [(1.0, 0.0), (0.9, 0.3), (-0.2, 1.1), (-1.0, -0.15), (0.05, -1.2), (0.8, 0.7)]
add("noisy", "d8psk_demodulate", {"symbols": enc_c(NOISY)}, d8_bits(NOISY),
    "points off the circle and off the grid, each step at least 5 degrees from a boundary")
X8 = [(1e300, 1e300), (-1e300, 3e299), (TINY, 2 * TINY), (-1e-310, -0.0), (1.0, -1e-300)]
add("extremes", "d8psk_demodulate", {"symbols": enc_c(X8)}, d8_bits(X8),
    "products of 1e300 and of subnormals")
add("zeros", "d8psk_demodulate",
    {"symbols": enc_c([(-1.0, -0.0), (-0.0, -0.0), (0.0, -1.0), (-0.0, 0.0)])}, [0] * 9,
    "zero samples make zero products, -0 parts too: step 0, bits 000")
add("reference_only", "d8psk_demodulate", {"symbols": [1.0]}, [], "one symbol, no bits")
err("empty", "d8psk_demodulate", "symbols must not be empty", {"symbols": []})
err("nan", "d8psk_demodulate", "symbols must be finite", {"symbols": [1.0, "nan"]})

# DBPSK bit error rate
getcontext().prec = 60


def dber(db):
    g = Decimal(10) ** (Decimal(repr(db)) / 10)
    return float(Decimal("0.5") * (-g).exp())


assert dber(0.0) == 0.18393972058572117  # 1/(2e) = 0.1839397205857211607977... by hand
for db in (-10.0, -3.0, 0.0, 4.5, 10.0, 13.0):
    add(f"{db:g}db", "dbpsk_ber_theory", {"eb_n0_db": db}, dber(db),
        "0.5 exp(-Eb/N0) (Proakis, differentially coherent BPSK) in 60-digit decimal")
    cases[-1]["tol"] = {"abs": 0.0, "rel": 1e-14}
add("minus_inf", "dbpsk_ber_theory", {"eb_n0_db": "-inf"}, 0.5, "Eb/N0 = 0: a fair guess, 1/2")
add("plus_inf", "dbpsk_ber_theory", {"eb_n0_db": "inf"}, 0.0, "infinite Eb/N0: no errors")
add("overflow", "dbpsk_ber_theory", {"eb_n0_db": 3100.0}, 0.0,
    "10^310 overflows the doubles: infinite, so 0")
add("underflow", "dbpsk_ber_theory", {"eb_n0_db": 30.0}, 0.0,
    "0.5 exp(-1000) is below the smallest subnormal: 0")
assert dber(30.0) == 0.0
err("nan", "dbpsk_ber_theory", "eb_n0_db must not be NaN", {"eb_n0_db": "nan"})

# Gray DQPSK bit error rate: Q1(a, b) - I0(ab) exp(-(a^2 + b^2)/2) / 2 with x = a^2/2 and
# y = b^2/2, Marcum's Q as exp(-x-y) sum_m x^m/m! sum_{k<=m} y^k/k! and I0(ab) as
# sum_k (xy)^k/k!^2; the k = m terms of the first sum are the second, so every term left is
# positive: Pb = exp(-2g) [sum_{k<m} x^m y^k/(m! k!) + sum_m (xy)^m/(2 m!^2)]
getcontext().prec = 90


def dqber(db):
    g = Decimal(10) ** (Decimal(repr(db)) / 10)
    r = Decimal(2).sqrt() / 2
    x, y = g * (1 - r), g * (1 + r)
    terms = int(float(y) + 40 * math.sqrt(float(y) + 1) + 60)
    total, xm, ym, cum = Decimal(0), Decimal(1), Decimal(1), Decimal(0)
    for m in range(terms):
        if m:
            xm, ym = xm * x / m, ym * y / m
        total += xm * cum + xm * ym / 2
        cum += ym
    return float(total * (-2 * g).exp())


assert dqber(-1000.0) == 0.5  # Eb/N0 = 1e-100: the half term of m = 0 alone
for db in (-10.0, -3.0, 0.0, 3.0, 6.0, 10.0, 13.0, 16.0, 20.0, 25.0):
    add(f"{db:g}db", "dqpsk_ber_theory", {"eb_n0_db": db}, dqber(db),
        "Marcum's Q and I0 as series of positive terms in 90-digit decimal (Proakis, Gray DQPSK), "
        "independent of the libraries' Simon-Divsalar integral; rel 1e-12 covers exp's rounding "
        "at exponents up to 2 Eb/N0")
    cases[-1]["tol"] = {"abs": 0.0, "rel": 1e-12}
add("minus_inf", "dqpsk_ber_theory", {"eb_n0_db": "-inf"}, 0.5, "Eb/N0 = 0: a fair guess, 1/2")
cases[-1]["tol"] = {"abs": 1e-15, "rel": 0.0}
add("plus_inf", "dqpsk_ber_theory", {"eb_n0_db": "inf"}, 0.0, "infinite Eb/N0: no errors")
add("underflow", "dqpsk_ber_theory", {"eb_n0_db": 40.0}, 0.0,
    "about exp(-(2 - sqrt 2) 10^4) is below the smallest subnormal: 0")
# where g (2 + sqrt2 sin) passes the doubles, though g does not (ADR 1003)
for db in (3077.5, 3080.0, 3082.5):
    add(f"{db:g}db", "dqpsk_ber_theory", {"eb_n0_db": db}, 0.0,
        "by hand: each term of the integrand is at most exp(-(2 - sqrt 2) g)/(sqrt 2 - 1), and "
        "past 30 dB that is far below 5e-324: 0 (ADR 1003)")
    cases[-1]["tol"] = {"abs": 0.0, "rel": 0.0}
err("nan", "dqpsk_ber_theory", "eb_n0_db must not be NaN", {"eb_n0_db": "nan"})

doc = {
    "schema": 1,
    "suite": "dpsk",
    "description": "Differential BPSK, QPSK, pi/4-QPSK and 8-PSK modulation and detection, and the DBPSK and "
                   "DQPSK bit error rates (conventions: Differential PSK, DBPSK BER theory, DQPSK "
                   "BER theory; ADR 0770 to 0774).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "dpsk.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/dpsk.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
