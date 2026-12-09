"""Writes vectors/cases/qam256.json, stdlib only.

Gray 256-QAM mapping, hard decisions and max-log LLRs (conventions: Bits and symbols, Soft
demapping; ADR 0776). Each axis level is (1 - 2a)(8 + (1 - 2b)(4 + (1 - 2c)(3 - 2d))) over
sqrt 170; the map's expected values are those quotients correctly rounded, from 60-digit decimal.
The hard decisions are by hand against the thresholds k/sqrt 170, each the quotient in double
precision as the convention says. The LLRs are the definition, min over bit 1 of |y - s|^2 minus
min over bit 0, taken over all 256 exact points in 60-digit decimal in units of 1/sqrt 170, and
rounded once; a hand check confirms one of them. The BER and SER theory is the closed form,
checked against a numerical integral over the 16-PAM decision intervals (ADR 0777).

Run from the repo root: python vectors/generators/qam256.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import math
import pathlib
import sys
from decimal import Decimal, getcontext

getcontext().prec = 60
R = Decimal(170).sqrt()
cases = []


def add(cid, op, args, expected, why, tol=None):
    case = {"id": f"{op}.{cid}", "op": op, "args": args, "expected": expected, "source": why}
    if tol is not None:
        case["tol"] = tol
    cases.append(case)


def err(cid, op, why, args):
    cases.append({"id": f"{op}.{cid}", "op": op, "args": args, "error": "invalid_argument",
                  "source": why})


def enc_c(zs):
    return {"re": [z[0] for z in zs], "im": [z[1] for z in zs]}


def level(a, b, c, d):
    return (1 - 2 * a) * (8 + (1 - 2 * b) * (4 + (1 - 2 * c) * (3 - 2 * d)))


def label(m):
    return [(m >> (7 - i)) & 1 for i in range(8)]


POINTS = [(level(*label(m)[:4]), level(*label(m)[4:])) for m in range(256)]  # integers


def qam(bits):
    out = []
    for n in range(0, len(bits), 8):
        i, q = level(*bits[n:n + 4]), level(*bits[n + 4:n + 8])
        out.append((float(i / R), float(q / R)))
    return enc_c(out)


def llr(zs, n0):
    out = []
    for re, im in zs:
        x, y = Decimal(re) * R, Decimal(im) * R
        d = [(x - i) ** 2 + (y - q) ** 2 for i, q in POINTS]
        for b in range(8):
            one = min(v for m, v in enumerate(d) if label(m)[b] == 1)
            zero = min(v for m, v in enumerate(d) if label(m)[b] == 0)
            out.append(float((one - zero) / 170 / Decimal(n0)))
    return out


# the levels: 0000, 0001, 0011, 0010, 0110, 0111, 0101, 0100 to 15, 13, ..., 1, by hand
assert [level(0, *label(m)[5:]) for m in (0, 1, 3, 2, 6, 7, 5, 4)] == [15, 13, 11, 9, 7, 5, 3, 1]
assert sum(i * i + q * q for i, q in POINTS) == 170 * 256  # unit average energy
T = [k / math.sqrt(170.0) for k in range(15)]

# mapping
ALL = [b for m in range(256) for b in label(m)]
add("all_labels", "qam256_map", {"bits": ALL}, qam(ALL),
    "every label 0 to 255 in order, levels over sqrt 170 correctly rounded from 60-digit decimal")
assert abs(qam(label(0))["re"][0] - 1.1504475) < 1e-7  # sqrt 170 = 13.0384048, by hand
add("empty", "qam256_map", {"bits": []}, {"re": [], "im": []}, "no bits, no symbols")
err("not_octets", "qam256_map", "256-QAM needs a multiple of 8 bits", {"bits": [0, 1, 1, 0, 1]})
err("not_a_bit", "qam256_map", "bits must be 0 or 1", {"bits": [0, 0, 0, 0, 0, 0, 0, 2]})
err("not_a_bit_first", "qam256_map", "bits must be 0 or 1", {"bits": [2, 0, 0, 0, 0, 0, 0, 0]})

# hard decisions
add("points", "qam256_demap_hard", {"symbols": qam(ALL)}, ALL, "each point decides its own label")
H = [(0.0, T[2]), (T[4], T[6]), (T[8], T[10]), (T[12], T[14]), (-T[8], -0.0),
     (1e300, -5e-324), (0.5, -1.2), (math.nextafter(T[8], 0), math.nextafter(T[2], 1))]
add("noisy_and_ties", "qam256_demap_hard", {"symbols": enc_c(H)},
    [0, 1, 0, 0, 0, 1, 0, 0,
     0, 1, 0, 1, 0, 1, 1, 0,
     0, 0, 1, 0, 0, 0, 1, 0,
     0, 0, 0, 1, 0, 0, 0, 0,
     1, 0, 1, 0, 0, 1, 0, 0,
     0, 0, 0, 0, 1, 1, 0, 0,
     0, 1, 1, 0, 1, 0, 0, 0,
     0, 1, 1, 0, 0, 1, 0, 1],
    "by hand, thresholds k/sqrt 170: on a threshold each bit is 0 there, so 0 and T2 decide "
    "0100, T4 0101, T6 0110, T8 and T10 0010, T12 0001, T14 0000; -0 decides 0100 and -5e-324 "
    "1100; 0.5 and -1.2 are 6.5 and -15.6 units, nearest 7 and -15; one ulp below T8 decides "
    "0110 and one above T2 0101")
add("empty", "qam256_demap_hard", {"symbols": {"re": [], "im": []}}, [], "no symbols, no bits")
err("nan", "qam256_demap_hard", "a NaN symbol has no nearest point",
    {"symbols": {"re": [1.0, "nan"], "im": [0.0, 0.0]}})
err("nan_q", "qam256_demap_hard", "a NaN in Q is refused",
    {"symbols": {"re": [1.0], "im": ["nan"]}})

# LLRs
TOL = {"abs": 1e-12, "rel": 1e-13}
by_hand = [(14.5 / math.sqrt(170.0), 0.5 / math.sqrt(170.0))]
add("by_hand", "qam256_demap_llr", {"symbols": enc_c(by_hand), "noise_variance": 0.5},
    llr(by_hand, 0.5), "by hand, in units of 1/sqrt 170: I = 14.5 is 0.5 from 15, 1.5 from 13, "
    "3.5 from 11, 7.5 from 7, 15.5 from -1; Q = 0.5 is 0.5 from 1, 1.5 from -1, 2.5 from 3, 4.5 "
    "from 5, 8.5 from 9: LLRs 240, 56, 12, 2, 2, -72, 20, 6 over 170 N0", TOL)
assert [round(v * 85, 9) for v in llr(by_hand, 0.5)] == [240, 56, 12, 2, 2, -72, 20, 6]
L = [(-1.3, 0.05), (0.4, -0.66), (0.0, 0.0), (2.0, -2.0), (0.123, 0.987)]
add("spread", "qam256_demap_llr", {"symbols": enc_c(L), "noise_variance": 0.01}, llr(L, 0.01),
    "inside, between and beyond the points, against the exact points in 60-digit decimal", TOL)
add("empty", "qam256_demap_llr", {"symbols": {"re": [], "im": []}, "noise_variance": 1.0}, [],
    "no symbols, no LLRs")
err("zero_noise", "qam256_demap_llr", "noise variance must be positive",
    {"symbols": [1.0], "noise_variance": 0.0})
err("nan_symbol", "qam256_demap_llr", "symbols must be finite",
    {"symbols": {"re": ["nan"], "im": [0.0]}, "noise_variance": 1.0})


# BER and SER theory: the closed form (conventions: EVM and BER), checked against the Gaussian
# integrated over the decision intervals of one 16-PAM axis (piecewise Simpson with one Richardson
# step), as error_rates.py checks 64-QAM
def simpson(f, a, b, n):
    h = (b - a) / n
    s = f(a) + f(b)
    for i in range(1, n):
        s += (4 if i % 2 else 2) * f(a + i * h)
    return s * h / 3


def richardson(f, a, b, n):
    coarse, fine = simpson(f, a, b, n), simpson(f, a, b, 2 * n)
    return fine + (fine - coarse) / 15


TERMS = [(15, 1), (14, 3), (-1, 5), (5, 9), (4, 11), (-5, 13), (-4, 15), (5, 17), (4, 19),
         (-3, 21), (-2, 23), (1, 25), (-1, 29)]


def closed(eb_n0):
    r = math.sqrt(4 * eb_n0 / 85)
    p = 0.9375 * math.erfc(r)
    return sum(c * math.erfc(m * r) for c, m in TERMS) / 64, p * (2 - p)


def by_integral(eb_n0):
    """One 16-PAM axis, levels -15..15 step 2 with the Gray labels above, noise sigma^2 =
    85/(8 Eb/N0) in level units."""
    sigma = math.sqrt(85 / (8 * eb_n0))
    labels = {level(*g): tuple(g) for g in (label(m)[4:] for m in range(16))}
    edges = [float(e) for e in range(-14, 15, 2)]
    region_bits = [labels[-15 + 2 * j] for j in range(16)]
    bit_err = sym_err = 0.0
    for lv, own in labels.items():
        lo, hi = lv - 40 * sigma, lv + 40 * sigma
        cuts = [lo] + [e for e in edges if lo < e < hi] + [hi]
        for x0, x1 in zip(cuts, cuts[1:]):
            region = sum((x0 + x1) / 2 > e for e in edges)
            wrong = sum(b != o for b, o in zip(region_bits[region], own))
            if wrong:
                mass = richardson(lambda v, c=lv: math.exp(-((v - c) ** 2) / (2 * sigma**2))
                                  / (sigma * math.sqrt(2 * math.pi)), x0, x1, 2000)
                bit_err += wrong * mass / 4
                sym_err += mass
    p = sym_err / 16
    return bit_err / 16, 2 * p - p * p


assert closed(0.0) == (0.5, 255 / 256)  # coefficients sum to 32, p = 15/16, by hand
SRC = ("closed form (conventions: EVM and BER; the square-QAM bit error sum for sqrt M = 16, "
       "its coefficients counted by hand from the Gray 16-PAM decision intervals), checked here "
       "against the Gaussian integrated over those intervals by Simpson, agreeing to 1e-10")
for db in (-20.0, -10.0, 0.0, 6.0, 12.0, 18.0, 24.0):
    g = 10 ** (db / 10)
    b, s = closed(g)
    ib, iser = by_integral(g)
    assert abs(ib / b - 1) < 1e-10 and abs(iser / s - 1) < 1e-10, (db, b, ib, s, iser)
    add(f"db_{db:g}", "qam256_ber_theory", {"eb_n0_db": db}, b, SRC, {"abs": 0, "rel": 1e-12})
    add(f"db_{db:g}", "qam256_ser_theory", {"eb_n0_db": db}, s, SRC, {"abs": 0, "rel": 1e-12})
for op, v, why in (("qam256_ber_theory", 0.5, "half the bits"),
                   ("qam256_ser_theory", 255 / 256, "255 of 256 points wrong")):
    add("minus_inf", op, {"eb_n0_db": "-inf"}, v,
        f"by hand: Eb/N0 = 0 makes every decision a fair guess: {why}", {"abs": 1e-15, "rel": 0})
    add("inf", op, {"eb_n0_db": "inf"}, 0.0, "by hand: no noise, no errors", {"abs": 0, "rel": 0})
    err("nan", op, "Eb/N0 must not be NaN", {"eb_n0_db": "nan"})

doc = {
    "schema": 1,
    "suite": "qam256",
    "description": "Gray 256-QAM mapping, hard decisions, max-log LLRs and AWGN error rates "
                   "(conventions: Bits and symbols, Soft demapping, EVM and BER; ADR 0776, "
                   "ADR 0777).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "qam256.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/qam256.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
