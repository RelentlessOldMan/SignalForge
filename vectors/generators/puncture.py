"""Writes vectors/cases/puncture.json from first principles, using only the Python standard library.
It does not import NumPy or SignalForge.

- puncture: keeps bit i of the code bits where pattern[i mod P] is 1, P the pattern's length
  (conventions: Puncturing; ADR 0910). The bits need not fill whole periods.
- depuncture: the inverse placement for a receiver: length positions, the kept ones filled with the
  LLRs in order and the punctured ones 0.0 (an erasure, no information either way).

Each value is computed by walking the positions one by one; the first cases are also written out by
hand and asserted.

Run from the repo root: python vectors/generators/puncture.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import pathlib
import sys

cases = []


def puncture(bits, pattern):
    return [b for i, b in enumerate(bits) if pattern[i % len(pattern)]]


def depuncture(llrs, pattern, length):
    it = iter(llrs)
    out = [next(it) if pattern[i % len(pattern)] else 0.0 for i in range(length)]
    assert next(it, None) is None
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


R23 = [1, 1, 0, 1]
R34 = [1, 1, 0, 1, 1, 0]

# puncture
bits8 = [1, 0, 1, 1, 0, 0, 1, 0]
assert puncture(bits8, R23) == [1, 0, 1, 0, 0, 0]
case(
    "rate_2_3",
    "puncture",
    {"bits": bits8, "pattern": R23},
    puncture(bits8, R23),
    "by hand: positions 2 and 6 dropped (pattern 1101 over 8 bits)",
)
bits12 = [1, 1, 0, 1, 0, 0, 1, 0, 1, 1, 1, 0]
assert puncture(bits12, R34) == [1, 1, 1, 0, 1, 0, 1, 1]
case(
    "rate_3_4",
    "puncture",
    {"bits": bits12, "pattern": R34},
    puncture(bits12, R34),
    "by hand: positions 2, 5, 8 and 11 dropped (pattern 110110 over 12 bits)",
)
case(
    "partial_period",
    "puncture",
    {"bits": [0, 1, 1, 0, 1], "pattern": R23},
    [0, 1, 0, 1],
    "by hand: 5 bits, position 2 dropped; the second period is cut short",
)
case(
    "pattern_longer",
    "puncture",
    {"bits": [1, 0, 1], "pattern": [1, 0, 0, 1, 1]},
    [1],
    "by hand: only the pattern's first 3 entries apply",
)
case(
    "keep_all",
    "puncture",
    {"bits": [1, 0, 0, 1, 1], "pattern": [1]},
    [1, 0, 0, 1, 1],
    "pattern [1] keeps every bit",
)
case(
    "odd_positions",
    "puncture",
    {"bits": [0, 1, 1, 1, 0, 0, 1], "pattern": [0, 1]},
    [1, 1, 0],
    "by hand: pattern 01 keeps positions 1, 3 and 5",
)
case("empty", "puncture", {"bits": [], "pattern": R23}, [], "no bits in, none out")
long_bits = [(i * 7 + i // 3) % 2 for i in range(40)]
case(
    "long",
    "puncture",
    {"bits": long_bits, "pattern": [1, 1, 1, 0, 0, 1, 1, 0]},
    puncture(long_bits, [1, 1, 1, 0, 0, 1, 1, 0]),
    "positions walked one by one: 40 bits, pattern 11100110",
)

for cid, args, source in (
    ("bits_two", {"bits": [0, 2, 1], "pattern": R23}, "a bit of 2"),
    ("pattern_empty", {"bits": [0, 1], "pattern": []}, "an empty pattern"),
    (
        "pattern_zeros",
        {"bits": [0, 1], "pattern": [0, 0, 0]},
        "a pattern that keeps nothing",
    ),
    ("pattern_two", {"bits": [0, 1], "pattern": [1, 2]}, "a pattern entry of 2"),
    ("bits_before_pattern", {"bits": [3], "pattern": []}, "both bad: bits"),
):
    err("puncture", cid, args, source)

# depuncture
llrs6 = [0.5, -1.25, 2.0, -0.75, 1.0, 3.0]
assert depuncture(llrs6, R23, 8) == [0.5, -1.25, 0.0, 2.0, -0.75, 1.0, 0.0, 3.0]
case(
    "rate_2_3",
    "depuncture",
    {"llrs": llrs6, "pattern": R23, "length": 8},
    depuncture(llrs6, R23, 8),
    "by hand: zeros at positions 2 and 6",
)
llrs8 = [1.5, -2.0, 0.25, -0.5, 4.0, 1.0, -3.0, 0.75]
case(
    "rate_3_4",
    "depuncture",
    {"llrs": llrs8, "pattern": R34, "length": 12},
    [1.5, -2.0, 0.0, 0.25, -0.5, 0.0, 4.0, 1.0, 0.0, -3.0, 0.75, 0.0],
    "by hand: zeros at positions 2, 5, 8 and 11",
)
case(
    "partial_period",
    "depuncture",
    {"llrs": [1.0, -1.0, 2.0, -2.0], "pattern": R23, "length": 5},
    [1.0, -1.0, 0.0, 2.0, -2.0],
    "by hand: 5 positions, position 2 an erasure",
)
case(
    "punctured_tail",
    "depuncture",
    {"llrs": [1.0, -1.0], "pattern": R23, "length": 3},
    [1.0, -1.0, 0.0],
    "by hand: the last position is punctured, so 2 LLRs fill 3 positions",
)
case(
    "empty",
    "depuncture",
    {"llrs": [], "pattern": R23, "length": 0},
    [],
    "length 0, no LLRs",
)
long_llrs = [((i * 37) % 11 - 5) / 4 for i in range(25)]
case(
    "long",
    "depuncture",
    {"llrs": long_llrs, "pattern": [1, 1, 1, 0, 0, 1, 1, 0], "length": 40},
    depuncture(long_llrs, [1, 1, 1, 0, 0, 1, 1, 0], 40),
    "positions walked one by one: 25 LLRs over 40 positions, pattern 11100110",
)
assert depuncture(puncture(long_bits, R34), R34, 40) == [
    b if R34[i % 6] else 0.0 for i, b in enumerate(long_bits)
]

for cid, args, source in (
    (
        "too_many",
        {"llrs": [1.0, 2.0, 3.0], "pattern": R23, "length": 3},
        "3 LLRs for 2 kept",
    ),
    ("too_few", {"llrs": [1.0], "pattern": R23, "length": 3}, "1 LLR for 2 kept"),
    (
        "length_negative",
        {"llrs": [], "pattern": R23, "length": -1},
        "a negative length",
    ),
    ("pattern_empty", {"llrs": [], "pattern": [], "length": 0}, "an empty pattern"),
    (
        "pattern_zeros",
        {"llrs": [], "pattern": [0], "length": 0},
        "a pattern that keeps nothing",
    ),
    (
        "pattern_two",
        {"llrs": [1.0], "pattern": [2], "length": 1},
        "a pattern entry of 2",
    ),
    (
        "pattern_before_length",
        {"llrs": [], "pattern": [], "length": -1},
        "both bad: pattern",
    ),
    (
        "length_before_size",
        {"llrs": [1.0], "pattern": [1], "length": -1},
        "both bad: length",
    ),
):
    err("depuncture", cid, args, source)

doc = {
    "schema": 1,
    "suite": "puncture",
    "description": "Puncturing and depuncturing (conventions: Puncturing; ADR 0910).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "puncture.json"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(json.dumps(doc)):
        sys.exit(f"{out} is out of date: run python vectors/generators/puncture.py")
    print(f"{out} is up to date")
    sys.exit(0)
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
out.write_text(
    head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n", encoding="utf-8", newline="\n"
)
print(f"wrote {out} ({len(cases)} cases)")
