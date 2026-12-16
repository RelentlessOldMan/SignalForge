"""Writes vectors/cases/hamming_code.json from first principles, using only the Python standard
library. It does not import NumPy or SignalForge.

- hamming_encode: the (2^r - 1, 2^r - 1 - r) Hamming code in Hamming's positional form
  (conventions: Hamming codes; ADR 0914). Positions 1 .. n; the parity bits sit at the powers of
  two, the data bits fill the other positions in order, and parity bit 2^j makes the XOR over the
  positions with bit j set zero.
- hamming_decode: nearest codeword, then the data bits.

Encoding here is by that definition, position by position. Decoding is by exhaustive search for the
nearest codeword over all 2^k codewords (k up to 11), not by syndrome; the code is perfect, so the
nearest codeword is unique for every received word. The (7, 4) cases are worked by hand.

Run from the repo root: python vectors/generators/hamming_code.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import pathlib
import sys

cases = []


def encode_block(data, r):
    n = (1 << r) - 1
    word = [0] * (n + 1)  # word[p] for position p = 1 .. n
    it = iter(data)
    for p in range(1, n + 1):
        if p & (p - 1):
            word[p] = next(it)
    for j in range(r):
        word[1 << j] = sum(word[p] for p in range(1, n + 1) if p >> j & 1) % 2
    return word[1:]


def encode(bits, r):
    k = (1 << r) - 1 - r
    return [b for i in range(0, len(bits), k) for b in encode_block(bits[i : i + k], r)]


def codebook(r):
    k = (1 << r) - 1 - r
    data = [[v >> (k - 1 - i) & 1 for i in range(k)] for v in range(1 << k)]
    return [(d, encode_block(d, r)) for d in data]


def decode(bits, r, book):
    n = (1 << r) - 1
    out = []
    for i in range(0, len(bits), n):
        y = bits[i : i + n]
        dist = [(sum(a != b for a, b in zip(c, y)), d) for d, c in book]
        best = min(e for e, _ in dist)
        winners = [d for e, d in dist if e == best]
        assert len(winners) == 1 and best <= 1
        out += winners[0]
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


def bits_of(n, k):
    """k pseudo-random bits from a fixed linear congruential generator."""
    out, s = [], n
    for _ in range(k):
        s = (1103515245 * s + 12345) % (1 << 31)
        out.append(s >> 30 & 1)
    return out


# (7, 4) by hand: data 1011 -> p1 = 0, p2 = 1, p4 = 0
assert encode([1, 0, 1, 1], 3) == [0, 1, 1, 0, 0, 1, 1]
assert encode([1, 0], 2) == [1, 1, 1, 0, 0, 0]

books = {r: codebook(r) for r in (2, 3, 4)}
assert {tuple(c) for _, c in books[3]} == {
    tuple(encode_block(d, 3)) for d, _ in books[3]
}

case(
    "by_hand",
    "hamming_encode",
    {"bits": [1, 0, 1, 1], "parity_bits": 3},
    [0, 1, 1, 0, 0, 1, 1],
    "by hand: p1 = d1^d2^d4, p2 = d1^d3^d4, p4 = d2^d3^d4",
)
case(
    "repetition",
    "hamming_encode",
    {"bits": [1, 0], "parity_bits": 2},
    [1, 1, 1, 0, 0, 0],
    "r = 2 is the (3, 1) repetition code",
)
for r, blocks, seed in ((3, 4, 1), (4, 3, 2), (5, 2, 3), (6, 1, 4)):
    k = (1 << r) - 1 - r
    data = bits_of(seed, k * blocks)
    case(
        f"r{r}",
        "hamming_encode",
        {"bits": data, "parity_bits": r},
        encode(data, r),
        "positional definition, parity at the powers of two",
    )
case("empty", "hamming_encode", {"bits": [], "parity_bits": 3}, [], "no blocks")

case(
    "by_hand",
    "hamming_decode",
    {"bits": [0, 1, 1, 0, 1, 1, 1], "parity_bits": 3},
    [1, 0, 1, 1],
    "by hand: syndrome 5, position 5 flipped back",
)
case(
    "repetition",
    "hamming_decode",
    {"bits": [1, 0, 1, 0, 0, 1], "parity_bits": 2},
    [1, 0],
    "majority of three",
)
for r, blocks, seed in ((2, 6, 5), (3, 7, 6), (4, 4, 7)):
    n = (1 << r) - 1
    k = n - r
    data = bits_of(seed, k * blocks)
    y = encode(data, r)
    # one error in each block but the first, at a different position each time
    for b in range(1, blocks):
        y[b * n + (3 * b) % n] ^= 1
    got = decode(y, r, books[r])
    assert got == data
    case(
        f"r{r}_errors",
        "hamming_decode",
        {"bits": y, "parity_bits": r},
        got,
        "nearest codeword by exhaustive search; one error per block",
    )
# two errors in a (7, 4) block: the nearest codeword is a wrong one
y = encode([0, 0, 0, 0], 3)
y[0] ^= 1
y[1] ^= 1
got = decode(y, 3, books[3])
assert got != [0, 0, 0, 0]
case(
    "two_errors",
    "hamming_decode",
    {"bits": y, "parity_bits": 3},
    got,
    "nearest codeword by exhaustive search; two errors miscorrect",
)
case("empty", "hamming_decode", {"bits": [], "parity_bits": 3}, [], "no blocks")

for op, cid, args, source in (
    (
        "hamming_encode",
        "bits_two",
        {"bits": [0, 2, 0, 1], "parity_bits": 3},
        "a bit of 2",
    ),
    ("hamming_encode", "r_one", {"bits": [0, 1, 0, 1], "parity_bits": 1}, "r below 2"),
    (
        "hamming_encode",
        "r_big",
        {"bits": [0, 1, 0, 1], "parity_bits": 17},
        "r above 16",
    ),
    (
        "hamming_encode",
        "partial",
        {"bits": [0, 1, 0, 1, 1], "parity_bits": 3},
        "not whole blocks",
    ),
    (
        "hamming_decode",
        "bits_two",
        {"bits": [0, 1, 0, 1, 0, 0, 2], "parity_bits": 3},
        "a bit of 2",
    ),
    (
        "hamming_decode",
        "r_zero",
        {"bits": [0, 1, 0, 1, 0, 0, 1], "parity_bits": 0},
        "r below 2",
    ),
    (
        "hamming_decode",
        "partial",
        {"bits": [0, 1, 0, 1], "parity_bits": 3},
        "not whole blocks",
    ),
    (
        "hamming_decode",
        "bits_before_r",
        {"bits": [2], "parity_bits": 1},
        "both bad: bits",
    ),
    (
        "hamming_decode",
        "r_before_length",
        {"bits": [0], "parity_bits": 1},
        "both bad: r",
    ),
):
    cases.append(
        {
            "id": f"{op}.{cid}",
            "op": op,
            "args": args,
            "error": "invalid_argument",
            "source": source,
        }
    )

doc = {
    "schema": 1,
    "suite": "hamming_code",
    "description": "Hamming codes (conventions: Hamming codes; ADR 0914).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "hamming_code.json"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(json.dumps(doc)):
        sys.exit(f"{out} is out of date: run python vectors/generators/hamming_code.py")
    print(f"{out} is up to date")
    sys.exit(0)
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
out.write_text(
    head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n", encoding="utf-8", newline="\n"
)
print(f"wrote {out} ({len(cases)} cases)")
