"""Writes vectors/cases/psk16.json, stdlib only.

Gray 16-PSK mapping, hard decisions and max-log LLRs (conventions: Bits and symbols, Soft
demapping; ADR 0782). Point p (0 to 15) is exp(j pi p/8) and carries the label p xor (p >> 1);
the map's expected values are cos and sin of pi p/8 from their Maclaurin series in 60-digit
decimal, rounded once. The hard decisions are by hand against the sector edges at odd multiples
of pi/16. The LLRs are the definition, min over bit 1 of |y - point|^2 minus min over bit 0, over
N0, taken in 60-digit decimal against the exact points and rounded once.

Run from the repo root: python vectors/generators/psk16.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import math
import pathlib
import sys
from decimal import Decimal, getcontext

getcontext().prec = 60


def pi():
    # Machin: pi = 16 atan(1/5) - 4 atan(1/239)
    def atan_inv(x):
        x = Decimal(x)
        total, term, n, sign = Decimal(0), 1 / x, 1, 1
        while abs(term) > Decimal(10) ** -70:
            total += sign * term / n
            term /= x * x
            n += 2
            sign = -sign
        return total
    return 16 * atan_inv(5) - 4 * atan_inv(239)


PI = pi()
assert str(PI)[:22] == "3.14159265358979323846"


def cos_sin(t):
    c, s, term, n = Decimal(0), Decimal(0), Decimal(1), 0
    while abs(term) > Decimal(10) ** -70:
        if n % 4 == 0:
            c += term
        elif n % 4 == 1:
            s += term
        elif n % 4 == 2:
            c -= term
        else:
            s -= term
        n += 1
        term = term * t / n
    return c, s


# exact points by position p; label of p is p xor (p >> 1)
# the series leaves about 1e-60 where the exact value is 0 (sin pi, cos pi/2, ...): set those to 0
POS = [tuple(v if abs(v) > Decimal(10) ** -50 else Decimal(0) for v in cos_sin(PI * p / 8))
       for p in range(16)]
POINT = {p ^ (p >> 1): POS[p] for p in range(16)}
c1, s1 = POS[1]
assert abs(c1 - Decimal("0.92387953251128675613")) < Decimal("1e-20")  # cos(pi/8) = sqrt(2 + sqrt 2)/2, by hand
assert abs(c1 - (2 + Decimal(2).sqrt()).sqrt() / 2) < Decimal("1e-50")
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


def label(bits):
    return 8 * bits[0] + 4 * bits[1] + 2 * bits[2] + bits[3]


def psk16(bits):
    out = []
    for n in range(0, len(bits), 4):
        c, s = POINT[label(bits[n:n + 4])]
        out.append((float(c), float(s)))
    return enc_c(out)


def bits_of(m):
    return [(m >> 3) & 1, (m >> 2) & 1, (m >> 1) & 1, m & 1]


def llr(zs, n0):
    out = []
    for re, im in zs:
        y = (Decimal(re), Decimal(im))
        d = {m: (y[0] - c) ** 2 + (y[1] - s) ** 2 for m, (c, s) in POINT.items()}
        for i in range(4):
            one = min(v for m, v in d.items() if bits_of(m)[i] == 1)
            zero = min(v for m, v in d.items() if bits_of(m)[i] == 0)
            out.append(float((one - zero) / Decimal(n0)))
    return out


# mapping, labels 0000 to 1111 in order
ALL = [b for m in range(16) for b in bits_of(m)]
add("all_labels", "psk16_map", {"bits": ALL}, psk16(ALL),
    "label m sits at the position p with p xor (p >> 1) = m: 0000 to 1111 at p = 0, 1, 3, 2, 7, "
    "6, 4, 5, 15, 14, 12, 13, 8, 9, 11, 10; cos and sin of pi p/8 from their series in 60-digit "
    "decimal", {"abs": 1e-15, "rel": 0})
assert psk16([0, 0, 1, 1]) == {"re": [0.7071067811865476], "im": [0.7071067811865476]}  # p = 2
assert psk16([1, 1, 0, 0]) == {"re": [-1.0], "im": [0.0]}  # p = 8, by hand
add("empty", "psk16_map", {"bits": []}, {"re": [], "im": []}, "no bits, no symbols")
SEQ = [0, 0, 0, 1, 1, 0, 0, 0, 0, 1, 1, 0]
add("sequence", "psk16_map", {"bits": SEQ}, psk16(SEQ),
    "quadruples taken MSB first, in order: 0001 at p = 1, 1000 at p = 15, 0110 at p = 4 (j)",
    {"abs": 1e-15, "rel": 0})
assert psk16(SEQ)["re"][2] == 0.0 and psk16(SEQ)["im"][2] == 1.0
err("not_quad", "psk16_map", "16-PSK needs a multiple of 4 bits", {"bits": [0, 1, 1]})
err("bit_2", "psk16_map", "bits must be 0 or 1", {"bits": [0, 0, 2, 0]})

# hard decisions
add("points", "psk16_demap_hard", {"symbols": psk16(ALL)}, ALL,
    "each point decides its own label")
HAND = [
    ((0.0, 0.0), 0),     # atan2(0, 0) = 0: p = 0, label 0000
    ((-0.0, 0.0), 12),   # atan2(+0, -0) = pi: 8 + 1/2 floors to 8, p = 8, label 8 xor 4 = 12
    ((2.0, 0.1), 0),     # 0.0500 rad < pi/16 = 0.19635: p = 0
    ((-3.0, 0.0), 12),   # pi: p = 8
    ((-3.0, -0.0), 12),  # -pi: -8 + 1/2 floors to -8, mod 16 is 8
    ((0.0, -0.5), 10),   # -pi/2: -4 + 1/2 floors to -4, p = 12, label 12 xor 6 = 10
    ((1.0, 0.18), 0),    # atan(0.18) = 0.17809 < pi/16: p = 0
    ((1.0, 0.22), 1),    # atan(0.22) = 0.21655 > pi/16: p = 1, label 1
    ((0.2, 0.95), 2),    # 1.36336 rad, over pi/8 is 3.4720: +1/2 floors to 3, label 3 xor 1 = 2
    ((-0.7, -0.75), 15),  # -2.32109 rad, over pi/8 is -5.9110: +1/2 floors to -6, p = 10, label 15
    ((1e-300, -1e-300), 9),  # -pi/4: -2 + 1/2 floors to -2, p = 14, label 14 xor 7 = 9
    ((1e300, 5e299), 1),  # atan(1/2) = 0.46365, over pi/8 is 1.1806: +1/2 floors to 1, label 1
]
for (x, y), m in HAND:
    p = int(math.floor(math.atan2(y, x) / (math.pi / 8) + 0.5)) % 16
    assert p ^ (p >> 1) == m, (x, y, p, m)
    a = math.atan2(y, x)
    assert abs(a / (math.pi / 8) + 0.5 - round(a / (math.pi / 8) + 0.5)) > 1e-3  # far from an edge
add("noisy_and_ties", "psk16_demap_hard", {"symbols": enc_c([z for z, _ in HAND])},
    [b for _, m in HAND for b in bits_of(m)],
    "by hand: p = floor(atan2(Q, I)/(pi/8) + 1/2) mod 16, label p xor (p >> 1); 0 of either sign "
    "on I with +0 on Q is angle 0 or pi; -0 on Q at negative I is -pi and still p = 8; tiny and "
    "huge symbols decide by angle alone")
add("empty", "psk16_demap_hard", {"symbols": {"re": [], "im": []}}, [], "no symbols, no bits")
err("nan", "psk16_demap_hard", "a NaN symbol has no nearest point",
    {"symbols": {"re": [1.0, "nan"], "im": [0.0, 0.0]}})
err("nan_q", "psk16_demap_hard", "a NaN in Q has no nearest point",
    {"symbols": {"re": [1.0], "im": ["nan"]}})

# LLRs
TOL = {"abs": 1e-13, "rel": 1e-13}
by_hand = [(1.0, 0.0)]
# nearest point with each bit set, from y = 1, by hand from the label table:
# b0 (8s): labels 8..15 sit at p = 15, 14, 12, 13, 8, 9, 11, 10 -> nearest p = 15, angle pi/8
# b1 (4s): labels 4..7 and 12..15 at p = 7, 6, 4, 5, 8, 9, 11, 10 -> nearest p = 4, angle pi/2
# b2 (2s): labels 2, 3, 6, 7, 10, 11, 14, 15 at p = 3, 2, 4, 5, 12, 13, 11, 10 -> nearest p = 2, pi/4
# b3 (1s): labels 1, 3, 5, 7, 9, 11, 13, 15 at p = 1, 2, 6, 5, 14, 13, 9, 10 -> nearest p = 1, pi/8
HAND_LLR = [4 * (1 - float(c1)), 4.0, 4 * (1 - 0.5 ** 0.5), 4 * (1 - float(c1))]
assert all(abs(a - b) < 1e-14 for a, b in zip(llr(by_hand, 0.5), HAND_LLR))
add("by_hand", "psk16_demap_llr", {"symbols": enc_c(by_hand), "noise_variance": 0.5},
    llr(by_hand, 0.5), "by hand: y = 1 is the point of 0000 and |y - e^(j t)|^2 = 2 - 2 cos t, so "
    "each LLR is (2 - 2 cos t)/0.5 at the nearest point with that bit 1: b0 at p = 15 (t = pi/8), "
    "b1 at p = 4 (pi/2), b2 at p = 2 (pi/4), b3 at p = 1 (pi/8): 0.30448, 4, 1.17157, 0.30448",
    TOL)
L = [(0.3, -0.2), (-0.9, 0.4), (0.0, 0.0), (1.7, 1.1), (-0.05, -1.3), (0.6, 0.62), (-2.5, 0.0)]
add("spread", "psk16_demap_llr", {"symbols": enc_c(L), "noise_variance": 0.2}, llr(L, 0.2),
    "inside, outside and at the centre of the circle, against the exact points in 60-digit "
    "decimal", TOL)
P = list(zip(psk16(ALL)["re"], psk16(ALL)["im"]))
add("points", "psk16_demap_llr", {"symbols": psk16(ALL), "noise_variance": 1.0}, llr(P, 1.0),
    "each point: its own label's signs, magnitudes from the exact points", TOL)
add("empty", "psk16_demap_llr", {"symbols": {"re": [], "im": []}, "noise_variance": 1.0}, [],
    "no symbols, no LLRs")
err("n0_zero", "psk16_demap_llr", "noise variance must be positive",
    {"symbols": [1.0], "noise_variance": 0.0})
err("n0_inf", "psk16_demap_llr", "noise variance must be finite",
    {"symbols": [1.0], "noise_variance": "inf"})
err("nan_symbol", "psk16_demap_llr", "symbols must be finite",
    {"symbols": {"re": [0.0], "im": ["nan"]}, "noise_variance": 1.0})

doc = {
    "schema": 1,
    "suite": "psk16",
    "description": "Gray 16-PSK mapping, hard decisions and max-log LLRs (conventions: Bits and "
                   "symbols, Soft demapping; ADR 0782).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "psk16.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/psk16.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
