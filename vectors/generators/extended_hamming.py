"""Writes vectors/cases/extended_hamming.json from first principles, using only the Python standard
library. It does not import NumPy or SignalForge.

- extended_hamming_encode: the (2^r, 2^r - 1 - r) extended Hamming code (conventions: Extended
  Hamming codes; ADR 0917). Each block is the positional Hamming block of positions 1 .. 2^r - 1
  (parity bits at the powers of two, data in the other positions in order) followed by one overall
  parity bit that makes the XOR of all 2^r bits zero.
- extended_hamming_decode: per block, the nearest codeword. A unique codeword at distance 0 gives
  status 0, one at distance 1 gives status 1 and its data; otherwise (several codewords at distance
  2, since the minimum distance is 4 and the covering radius 2) status 2 and the received data
  positions as they stand.

Encoding here is by that definition, position by position. Decoding is by exhaustive search over
all 2^k codewords (k up to 11), not by syndrome. The (8, 4) cases are worked by hand.

Run from the repo root: python vectors/generators/extended_hamming.py [--check]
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
    word = word[1:]
    return word + [sum(word) % 2]


def encode(bits, r):
    k = (1 << r) - 1 - r
    return [b for i in range(0, len(bits), k) for b in encode_block(bits[i : i + k], r)]


def codebook(r):
    k = (1 << r) - 1 - r
    data = [[v >> (k - 1 - i) & 1 for i in range(k)] for v in range(1 << k)]
    return [(d, encode_block(d, r)) for d in data]


def data_positions(r):
    return [p - 1 for p in range(1, 1 << r) if p & (p - 1)]


def decode(bits, r, book):
    size = 1 << r
    out, status = [], []
    for i in range(0, len(bits), size):
        y = bits[i : i + size]
        dist = [(sum(a != b for a, b in zip(c, y)), d) for d, c in book]
        best = min(e for e, _ in dist)
        winners = [d for e, d in dist if e == best]
        assert best <= 2
        if best <= 1:
            assert len(winners) == 1
            out += winners[0]
            status.append(best)
        else:
            assert len(winners) > 1
            out += [y[p] for p in data_positions(r)]
            status.append(2)
    return {"bits": out, "status": status}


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


# (8, 4) by hand: data 1011 -> Hamming 0110011, four ones, overall parity 0
assert encode([1, 0, 1, 1], 3) == [0, 1, 1, 0, 0, 1, 1, 0]
assert encode([1, 0], 2) == [1, 1, 1, 1, 0, 0, 0, 0]

books = {r: codebook(r) for r in (2, 3, 4)}
for r, book in books.items():
    words = [c for _, c in book]
    assert (
        min(sum(a != b for a, b in zip(u, v)) for u in words for v in words if u != v)
        == 4
    )

case(
    "by_hand",
    "extended_hamming_encode",
    {"bits": [1, 0, 1, 1], "parity_bits": 3},
    [0, 1, 1, 0, 0, 1, 1, 0],
    "by hand: Hamming (7, 4) 0110011, then the XOR of its seven bits, 0",
)
case(
    "odd_weight",
    "extended_hamming_encode",
    {"bits": [1, 0, 0, 0], "parity_bits": 3},
    [1, 1, 1, 0, 0, 0, 0, 1],
    "by hand: Hamming (7, 4) 1110000, three ones, so the overall bit is 1",
)
case(
    "repetition",
    "extended_hamming_encode",
    {"bits": [1, 0], "parity_bits": 2},
    [1, 1, 1, 1, 0, 0, 0, 0],
    "r = 2 is the (4, 1) repetition code",
)
for r, blocks, seed in ((3, 4, 11), (4, 3, 12), (5, 2, 13), (6, 1, 14)):
    k = (1 << r) - 1 - r
    data = bits_of(seed, k * blocks)
    case(
        f"r{r}",
        "extended_hamming_encode",
        {"bits": data, "parity_bits": r},
        encode(data, r),
        "positional definition, parity at the powers of two, then the overall parity bit",
    )
case(
    "empty", "extended_hamming_encode", {"bits": [], "parity_bits": 3}, [], "no blocks"
)

case(
    "by_hand",
    "extended_hamming_decode",
    {"bits": [0, 1, 1, 0, 1, 1, 1, 0, 0, 1, 1, 0, 0, 1, 1, 0], "parity_bits": 3},
    {"bits": [1, 0, 1, 1, 1, 0, 1, 1], "status": [1, 0]},
    "by hand: block 1 has syndrome 5 and odd parity, position 5 flipped back; block 2 is clean",
)
case(
    "overall_bit",
    "extended_hamming_decode",
    {"bits": [0, 1, 1, 0, 0, 1, 1, 1], "parity_bits": 3},
    {"bits": [1, 0, 1, 1], "status": [1]},
    "by hand: syndrome 0 and odd parity, so the overall bit itself was wrong",
)
case(
    "double",
    "extended_hamming_decode",
    {"bits": [1, 0, 1, 0, 0, 1, 1, 0], "parity_bits": 3},
    {"bits": [1, 0, 1, 1], "status": [2]},
    "by hand: positions 1 and 2 flipped, syndrome 3 with even parity; detected, data as received",
)
for r, seed in ((2, 15), (3, 16), (4, 17)):
    size = 1 << r
    k = size - 1 - r
    patterns = [[], [0], [size - 1], [1, size - 1], [2, 3], [0, 1, 2], [size // 2]]
    data = bits_of(seed, k * len(patterns))
    y = encode(data, r)
    for b, errors in enumerate(patterns):
        for e in errors:
            y[b * size + e] ^= 1
    got = decode(y, r, books[r])
    assert got["status"] == [0, 1, 1, 2, 2, 1, 1]
    case(
        f"r{r}_errors",
        "extended_hamming_decode",
        {"bits": y, "parity_bits": r},
        got,
        "nearest codeword by exhaustive search; per block no error, one, one in the overall bit, "
        "two, two, three (miscorrected) and one",
    )
case(
    "empty",
    "extended_hamming_decode",
    {"bits": [], "parity_bits": 3},
    {"bits": [], "status": []},
    "no blocks",
)

for op, cid, args, source in (
    (
        "extended_hamming_encode",
        "bits_two",
        {"bits": [0, 2, 0, 1], "parity_bits": 3},
        "a 2",
    ),
    (
        "extended_hamming_encode",
        "r_one",
        {"bits": [0, 1, 0, 1], "parity_bits": 1},
        "r below 2",
    ),
    (
        "extended_hamming_encode",
        "r_big",
        {"bits": [0, 1], "parity_bits": 17},
        "r above 16",
    ),
    (
        "extended_hamming_encode",
        "partial",
        {"bits": [0, 1, 0], "parity_bits": 3},
        "part block",
    ),
    (
        "extended_hamming_decode",
        "bits_two",
        {"bits": [0, 1, 0, 1, 0, 0, 2, 0], "parity_bits": 3},
        "a bit of 2",
    ),
    (
        "extended_hamming_decode",
        "r_zero",
        {"bits": [0] * 8, "parity_bits": 0},
        "r below 2",
    ),
    (
        "extended_hamming_decode",
        "partial",
        {"bits": [0, 1, 0, 1, 0, 0, 1], "parity_bits": 3},
        "seven bits: a Hamming block, not an extended one",
    ),
    (
        "extended_hamming_decode",
        "bits_before_r",
        {"bits": [3], "parity_bits": 1},
        "both bad: bits checked first",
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
    "suite": "extended_hamming",
    "description": "Extended Hamming codes (conventions: Extended Hamming codes; ADR 0917).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "extended_hamming.json"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(json.dumps(doc)):
        sys.exit(
            f"{out} is out of date: run python vectors/generators/extended_hamming.py"
        )
    print(f"{out} is up to date")
    sys.exit(0)
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
out.write_text(
    head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n", encoding="utf-8", newline="\n"
)
print(f"wrote {out} ({len(cases)} cases)")
