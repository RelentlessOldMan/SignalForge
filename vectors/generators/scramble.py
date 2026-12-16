"""Writes vectors/cases/scramble.json from first principles, using only the Python standard library.
It does not import NumPy or SignalForge.

- scramble: the self-synchronizing (multiplicative) scrambler of 1 + sum g_i x^i of degree m
  (conventions: Scramblers; ADR 0912): y[t] = x[t] XOR (XOR over g_i = 1 of y[t - i]).
- descramble: x[t] = y[t] XOR (XOR over g_i = 1 of y[t - i]).
- seed: the m outputs before the stream, y[-m] in its top bit and y[-1] in bit 0; default 0.

Computed here on a list that holds the seed's bits followed by the outputs, indexing back by i,
not on a register. The first cases are worked by hand and asserted; every case is checked to round
trip, and scrambling zeros is checked to continue the LFSR recurrence a[t] = XOR g_i a[t - i].

Run from the repo root: python vectors/generators/scramble.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import pathlib
import sys

cases = []


def taps(poly):
    return [i for i in range(1, poly.bit_length()) if poly >> i & 1]


def history(poly, seed):
    m = poly.bit_length() - 1
    return [seed >> (m - 1 - j) & 1 for j in range(m)]  # y[-m] .. y[-1]


def scramble(bits, poly, seed=0):
    y = history(poly, seed)
    m = len(y)
    for x in bits:
        t = len(y)
        v = x
        for i in taps(poly):
            v ^= y[t - i]
        y.append(v)
    return y[m:]


def descramble(bits, poly, seed=0):
    y = history(poly, seed) + list(bits)
    m = poly.bit_length() - 1
    out = []
    for t in range(m, len(y)):
        v = y[t]
        for i in taps(poly):
            v ^= y[t - i]
        out.append(v)
    return out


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
        {
            "id": f"{op}.{cid}",
            "op": op,
            "args": args,
            "error": "invalid_argument",
            "source": source,
        }
    )


def bits_of(n, k):
    """k pseudo-random bits from a fixed linear congruential generator."""
    out, s = [], n
    for _ in range(k):
        s = (1103515245 * s + 12345) % (1 << 31)
        out.append(s >> 30 & 1)
    return out


P3 = 0b1011  # 1 + x + x^3
V34 = (1 << 23) | (1 << 18) | 1  # 1 + x^18 + x^23
ATM = (1 << 43) | 1  # 1 + x^43
G1 = (1 << 10) | (1 << 3) | 1

x6 = [1, 0, 0, 1, 1, 0]
assert scramble(x6, P3) == [1, 1, 1, 1, 1, 0]
assert scramble([0, 0, 0], P3, 0b100) == [1, 1, 1]

# scrambling zeros continues the LFSR from the seed
for poly, seed in ((G1, 0b1011001110), (P3, 1)):
    m = poly.bit_length() - 1
    a = history(poly, seed)
    for t in range(m, m + 60):
        v = 0
        for i in taps(poly):
            v ^= a[t - i]
        a.append(v)
    assert scramble([0] * 60, poly, seed) == a[m:]

scramble_cases = [
    (
        "by_hand",
        {"bits": x6, "poly": P3},
        "by hand: y[t] = x[t] ^ y[t-1] ^ y[t-3] from zeros",
    ),
    (
        "by_hand_seed",
        {"bits": [0, 0, 0], "poly": P3, "seed": 0b100},
        "by hand: y[-3] = 1, so the zeros come out 1 1 1",
    ),
    (
        "zeros_g1",
        {"bits": [0] * 40, "poly": G1, "seed": 0b1011001110},
        "the recurrence a[t] = a[t-3] ^ a[t-10] continued from the seed",
    ),
    (
        "v34",
        {"bits": bits_of(1, 80), "poly": V34, "seed": 12345},
        "recurrence, 1 + x^18 + x^23",
    ),
    (
        "atm",
        {"bits": bits_of(2, 100), "poly": ATM, "seed": (1 << 43) - 3},
        "recurrence, 1 + x^43",
    ),
    ("degree_one", {"bits": [1, 0, 0, 1, 0], "poly": 0b11}, "1 + x: a running XOR"),
    ("empty", {"bits": [], "poly": V34, "seed": 7}, "no bits in, none out"),
]
for cid, args, source in scramble_cases:
    seed = args.get("seed", 0)
    y = scramble(args["bits"], args["poly"], seed)
    assert descramble(y, args["poly"], seed) == args["bits"]
    case(cid, "scramble", args, y, source)
    case(
        cid,
        "descramble",
        {**args, "bits": y},
        args["bits"],
        source + "; descrambled back",
    )

assert scramble([1, 0, 0, 1, 0], 0b11) == [1, 1, 1, 0, 0]

# the descrambler resynchronizes after m bits whatever its seed
x = bits_of(3, 60)
y = scramble(x, V34, 4242)
z = descramble(y, V34, 0)
assert z[23:] == x[23:] and z[:23] != x[:23]
case(
    "wrong_seed",
    "descramble",
    {"bits": y, "poly": V34},
    z,
    "recurrence; scrambled with seed 4242, descrambled with 0: right from bit 23 on",
)

for op in ("scramble", "descramble"):
    for cid, args, source in (
        ("bits_two", {"bits": [0, 2], "poly": P3}, "a bit of 2"),
        ("poly_even", {"bits": [0, 1], "poly": 0b1010}, "no constant term"),
        ("poly_one", {"bits": [0, 1], "poly": 1}, "degree 0"),
        ("poly_zero", {"bits": [0, 1], "poly": 0}, "poly 0"),
        ("poly_negative", {"bits": [0, 1], "poly": -3}, "a negative poly"),
        (
            "seed_wide",
            {"bits": [0, 1], "poly": P3, "seed": 8},
            "seed of 4 bits for degree 3",
        ),
        ("seed_negative", {"bits": [0, 1], "poly": P3, "seed": -1}, "a negative seed"),
        ("bits_before_poly", {"bits": [2], "poly": 0b1010}, "both bad: bits"),
        (
            "poly_before_seed",
            {"bits": [0], "poly": 0b1010, "seed": -1},
            "both bad: poly",
        ),
    ):
        err(op, cid, args, source)

doc = {
    "schema": 1,
    "suite": "scramble",
    "description": "Self-synchronizing scramblers (conventions: Scramblers; ADR 0912).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "scramble.json"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(json.dumps(doc)):
        sys.exit(f"{out} is out of date: run python vectors/generators/scramble.py")
    print(f"{out} is up to date")
    sys.exit(0)
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
out.write_text(
    head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n", encoding="utf-8", newline="\n"
)
print(f"wrote {out} ({len(cases)} cases)")
