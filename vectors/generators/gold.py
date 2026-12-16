"""Writes vectors/cases/gold.json from first principles, using only the Python standard library.
It does not import NumPy or SignalForge.

- lfsr_sequence: a Fibonacci LFSR (conventions: LFSR sequences and Gold codes; ADR 0909). The
  polynomial 1 + sum g_i x^i of degree m gives a[t] = XOR over g_i = 1 of a[t - i]; the seed is
  the first m bits, a[0] in its top bit. Computed here on a plain list, not a register.
- gold_code: c[t] = a[t] XOR b[(t - shift) mod N] over one period N = 2^m - 1, a and b the
  sequences of the two polynomials from the all-ones seed.

GPS C/A codes check both: G1 = 1 + x^3 + x^10 and G2 = 1 + x^2 + x^3 + x^6 + x^8 + x^9 + x^10,
both registers starting all ones. Each PRN is computed three ways and they must agree: the
interface specification's register with its two G2 phase-selector taps (simulated stage by stage),
gold_code with that PRN's G2 delay in chips, and the published first 10 chips in octal.

Run from the repo root: python vectors/generators/gold.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import pathlib
import sys

cases = []

# PRN: (G2 phase-selector taps, G2 delay in chips, first 10 chips in octal), IS-GPS-200 Table 3-Ia
GPS = {
    1: ((2, 6), 5, 0o1440),
    2: ((3, 7), 6, 0o1620),
    3: ((4, 8), 7, 0o1710),
    4: ((5, 9), 8, 0o1744),
    5: ((1, 9), 17, 0o1133),
    6: ((2, 10), 18, 0o1455),
    7: ((1, 8), 139, 0o1131),
    8: ((2, 9), 140, 0o1454),
    9: ((3, 10), 141, 0o1626),
    10: ((2, 3), 251, 0o1504),
    11: ((3, 4), 252, 0o1642),
    12: ((5, 6), 254, 0o1750),
    13: ((6, 7), 255, 0o1764),
    14: ((7, 8), 256, 0o1772),
    15: ((8, 9), 257, 0o1775),
    16: ((9, 10), 258, 0o1776),
    17: ((1, 4), 469, 0o1156),
    18: ((2, 5), 470, 0o1467),
    19: ((3, 6), 471, 0o1633),
    20: ((4, 7), 472, 0o1715),
    21: ((5, 8), 473, 0o1746),
    22: ((6, 9), 474, 0o1763),
    23: ((1, 3), 509, 0o1063),
    24: ((4, 6), 512, 0o1706),
    25: ((5, 7), 513, 0o1743),
    26: ((6, 8), 514, 0o1761),
    27: ((7, 9), 515, 0o1770),
    28: ((8, 10), 516, 0o1774),
    29: ((1, 6), 859, 0o1127),
    30: ((2, 7), 860, 0o1453),
    31: ((3, 8), 861, 0o1625),
    32: ((4, 9), 862, 0o1712),
}
G1 = (1 << 10) | (1 << 3) | 1
G2 = (1 << 10) | (1 << 9) | (1 << 8) | (1 << 6) | (1 << 3) | (1 << 2) | 1


def lfsr(poly, n, seed=None):
    m = poly.bit_length() - 1
    s = (1 << m) - 1 if seed is None else seed
    a = [(s >> (m - 1 - j)) & 1 for j in range(m)]
    taps = [i for i in range(1, m + 1) if (poly >> i) & 1]
    while len(a) < n:
        t = len(a)
        v = 0
        for i in taps:
            v ^= a[t - i]
        a.append(v)
    return a[:n]


def gold(p1, p2, shift):
    m = p1.bit_length() - 1
    n = (1 << m) - 1
    a, b = lfsr(p1, n), lfsr(p2, n)
    return [a[t] ^ b[(t - shift) % n] for t in range(n)]


def gps_register(taps):
    """The C/A code as the interface specification draws it: two 10-stage registers, stage 1
    first, all ones; G1 feeds back stages 3 and 10, G2 stages 2, 3, 6, 8, 9 and 10; the chip is
    G1's stage 10 XOR the two selected G2 stages."""
    g1, g2 = [1] * 10, [1] * 10
    out = []
    for _ in range(1023):
        out.append(g1[9] ^ g2[taps[0] - 1] ^ g2[taps[1] - 1])
        f1 = g1[2] ^ g1[9]
        f2 = g2[1] ^ g2[2] ^ g2[5] ^ g2[7] ^ g2[8] ^ g2[9]
        g1 = [f1, *g1[:9]]
        g2 = [f2, *g2[:9]]
    return out


def period(poly):
    m = poly.bit_length() - 1
    a = lfsr(poly, 2 * (1 << m) + m)
    for p in range(1, (1 << m) + 1):
        if a[p : p + m] == a[:m]:
            return p
    return None


assert period(G1) == period(G2) == 1023
for prn, (taps, delay, octal) in GPS.items():
    code = gps_register(taps)
    assert code == gold(G1, G2, delay), prn
    assert int("".join(map(str, code[:10])), 2) == octal, prn


def case(cid, op, args, expected, source):
    cases.append(
        {
            "id": f"{op}.{cid}",
            "op": op,
            "args": args,
            "expected": expected,
            "tol": {"abs": 0, "rel": 0},
            "source": source,
        }
    )


def err(op, cid, args, source):
    cases.append(
        {"id": f"{op}.{cid}", "op": op, "args": args, "error": "invalid_argument", "source": source}
    )


# lfsr_sequence
case(
    "g1_gps",
    "lfsr_sequence",
    {"poly": G1, "num_bits": 40},
    lfsr(G1, 40),
    "recurrence a[t] = a[t-3] ^ a[t-10] from ten ones: GPS G1, whose period is checked as 1023",
)
case(
    "prbs7_seed",
    "lfsr_sequence",
    {"poly": (1 << 7) | (1 << 6) | 1, "num_bits": 30, "seed": 0b1010011},
    lfsr((1 << 7) | (1 << 6) | 1, 30, 0b1010011),
    "recurrence a[t] = a[t-6] ^ a[t-7] (x^7 + x^6 + 1), seed 1010011 as the first 7 bits",
)
case(
    "degree_one",
    "lfsr_sequence",
    {"poly": 0b11, "num_bits": 5},
    [1, 1, 1, 1, 1],
    "by hand: 1 + x gives a[t] = a[t-1], all ones from the seed 1",
)
case(
    "non_primitive",
    "lfsr_sequence",
    {"poly": (1 << 4) | 1, "num_bits": 12, "seed": 0b1000},
    [1, 0, 0, 0] * 3,
    "by hand: 1 + x^4 (not primitive) repeats its seed with period 4",
)
case(
    "past_period",
    "lfsr_sequence",
    {"poly": 0b1011, "num_bits": 20},
    lfsr(0b1011, 20),
    "recurrence a[t] = a[t-1] ^ a[t-3] from 111, past the period of 7",
)
case(
    "empty",
    "lfsr_sequence",
    {"poly": 0b1011, "num_bits": 0},
    [],
    "by hand: no bits",
)
case(
    "fewer_than_seed",
    "lfsr_sequence",
    {"poly": 0b1011, "num_bits": 2, "seed": 0b011},
    [0, 1],
    "by hand: the first two bits of the seed 011",
)
case(
    "degree_30",
    "lfsr_sequence",
    {"poly": (1 << 30) | (1 << 29) | (1 << 28) | (1 << 7) | 1, "num_bits": 64},
    lfsr((1 << 30) | (1 << 29) | (1 << 28) | (1 << 7) | 1, 64),
    "recurrence over taps 7, 28, 29 and 30 from thirty ones",
)

# gold_code
for prn in (1, 2, 7, 19, 32):
    taps, delay, octal = GPS[prn]
    case(
        f"gps_prn{prn}",
        "gold_code",
        {"poly1": G1, "poly2": G2, "shift": delay},
        gold(G1, G2, delay),
        f"GPS C/A PRN {prn} (IS-GPS-200): the register with G2 taps {taps[0]} and {taps[1]}, "
        f"equal to G2 delayed by {delay} chips, first 10 chips {octal:o} octal",
    )
P5A, P5B = 0b100101, 0b111101  # x^5 + x^2 + 1 and x^5 + x^4 + x^3 + x^2 + 1, 45 and 75 octal
for shift in (0, 3, 30):
    case(
        f"m5_shift{shift}",
        "gold_code",
        {"poly1": P5A, "poly2": P5B, "shift": shift},
        gold(P5A, P5B, shift),
        f"the recurrences of 45 and 75 octal from all ones, the second delayed by {shift} mod 31",
    )
case(
    "degree_two",
    "gold_code",
    {"poly1": 0b111, "poly2": 0b111, "shift": 1},
    [1, 0, 1],
    "by hand: 1 + x + x^2 gives 110 repeating, delayed by one 011; XOR 101",
)
assert gold(0b111, 0b111, 1) == [1, 0, 1]

# errors
for cid, args, source in (
    ("poly_no_constant", {"poly": 0b110, "num_bits": 4}, "the polynomial needs its 1"),
    ("poly_one", {"poly": 1, "num_bits": 4}, "degree 0 is refused"),
    ("poly_zero", {"poly": 0, "num_bits": 4}, "0 is not a polynomial of degree 1 or more"),
    ("poly_negative", {"poly": -3, "num_bits": 4}, "a negative polynomial"),
    ("poly_degree_31", {"poly": (1 << 31) | 1, "num_bits": 4}, "degree above 30 is refused"),
    ("num_bits_negative", {"poly": 0b1011, "num_bits": -1}, "a negative count"),
    ("seed_zero", {"poly": 0b1011, "num_bits": 4, "seed": 0}, "the all-zero seed is refused"),
    ("seed_too_wide", {"poly": 0b1011, "num_bits": 4, "seed": 8}, "a seed of m + 1 bits"),
    ("poly_before_num_bits", {"poly": 0b110, "num_bits": -1}, "both bad: poly first"),
    ("num_bits_before_seed", {"poly": 0b1011, "num_bits": -1, "seed": 0}, "both bad: num_bits"),
):
    err("lfsr_sequence", cid, args, source)
for cid, args, source in (
    ("poly1_no_constant", {"poly1": 0b110, "poly2": 0b111, "shift": 0}, "poly1 needs its 1"),
    ("poly2_no_constant", {"poly1": 0b111, "poly2": 0b110, "shift": 0}, "poly2 needs its 1"),
    ("degree_one", {"poly1": 0b11, "poly2": 0b11, "shift": 0}, "degree 1 is refused"),
    (
        "degree_25",
        {"poly1": (1 << 25) | 1, "poly2": (1 << 25) | 1, "shift": 0},
        "degree above 24 is refused",
    ),
    ("degrees_differ", {"poly1": 0b111, "poly2": 0b1011, "shift": 0}, "degrees must match"),
    ("shift_period", {"poly1": 0b111, "poly2": 0b111, "shift": 3}, "shift must be below 2^m - 1"),
    ("shift_negative", {"poly1": 0b111, "poly2": 0b111, "shift": -1}, "a negative shift"),
    ("poly1_before_poly2", {"poly1": 0b110, "poly2": 0b1011, "shift": 0}, "both bad: poly1"),
    ("poly2_before_shift", {"poly1": 0b111, "poly2": 0b1011, "shift": -1}, "both bad: poly2"),
):
    err("gold_code", cid, args, source)

doc = {
    "schema": 1,
    "suite": "gold",
    "description": "LFSR sequences and Gold codes (conventions: LFSR sequences and Gold codes; "
    "ADR 0909).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "gold.json"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(json.dumps(doc)):
        sys.exit(f"{out} is out of date: run python vectors/generators/gold.py")
    print(f"{out} is up to date")
    sys.exit(0)
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
out.write_text(head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n", encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
