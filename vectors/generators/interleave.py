"""Writes vectors/cases/interleave.json from first principles, using only the Python standard library.
It does not import NumPy or SignalForge.

- block_interleave: each block of R * C values is written into an R x C array row by row and read
  out column by column (conventions: Block interleaving; ADR 0911), so out[c R + r] = in[r C + c]
  within the block. The length must be a whole number of blocks.
- block_deinterleave: the inverse with the same R and C, which is block_interleave with R and C
  swapped.

Each value is computed by filling a list of rows and reading its columns; the first cases are also
written out by hand and asserted.

Run from the repo root: python vectors/generators/interleave.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import pathlib
import sys

cases = []


def interleave(values, rows, columns):
    out = []
    size = rows * columns
    for start in range(0, len(values), size):
        block = values[start : start + size]
        grid = [block[r * columns : (r + 1) * columns] for r in range(rows)]
        out += [grid[r][c] for c in range(columns) for r in range(rows)]
    return out


def deinterleave(values, rows, columns):
    out = []
    size = rows * columns
    for start in range(0, len(values), size):
        block = values[start : start + size]
        cols = [block[c * rows : (c + 1) * rows] for c in range(columns)]
        out += [cols[c][r] for r in range(rows) for c in range(columns)]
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


six = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0]
assert interleave(six, 2, 3) == [0.0, 3.0, 1.0, 4.0, 2.0, 5.0]
assert deinterleave([0.0, 3.0, 1.0, 4.0, 2.0, 5.0], 2, 3) == six
twelve = [float(i) for i in range(12)]
assert interleave(twelve, 3, 4) == [0, 4, 8, 1, 5, 9, 2, 6, 10, 3, 7, 11]

for op, f in (("block_interleave", interleave), ("block_deinterleave", deinterleave)):
    case(
        "two_by_three",
        op,
        {"values": six, "rows": 2, "columns": 3},
        f(six, 2, 3),
        "by hand: rows [0 1 2] and [3 4 5]",
    )
    case(
        "three_by_four",
        op,
        {"values": twelve, "rows": 3, "columns": 4},
        f(twelve, 3, 4),
        "by hand: rows [0..3], [4..7], [8..11]",
    )
    mixed = [
        1.5,
        -2.0,
        0.25,
        7.0,
        -0.5,
        3.0,
        9.0,
        -4.0,
        0.0,
        2.5,
        -1.0,
        6.0,
        8.0,
        -3.5,
        0.75,
    ]
    case(
        "three_blocks",
        op,
        {"values": mixed, "rows": 5, "columns": 1},
        f(mixed, 5, 1),
        "a 5 x 1 array leaves each block as it is",
    )
    case(
        "row",
        op,
        {"values": six, "rows": 1, "columns": 6},
        f(six, 1, 6),
        "a 1 x 6 array leaves the block as it is",
    )
    long_values = [float((i * 13) % 17 - 8) for i in range(60)]
    case(
        "four_by_five_three_blocks",
        op,
        {"values": long_values, "rows": 4, "columns": 5},
        f(long_values, 4, 5),
        "rows filled and columns read for each of 3 blocks of 20",
    )
    case(
        "five_by_four_three_blocks",
        op,
        {"values": long_values, "rows": 5, "columns": 4},
        f(long_values, 5, 4),
        "rows filled and columns read for each of 3 blocks of 20",
    )
    case("empty", op, {"values": [], "rows": 3, "columns": 5}, [], "no blocks")
    case(
        "empty_huge_blocks",
        op,
        {"values": [], "rows": 2147483647, "columns": 2147483647},
        [],
        "no blocks, though one block of (2^31 - 1)^2 values could not be held (ADR 0982)",
    )
    for cid, args, source in (
        ("rows_zero", {"values": [0.0, 1.0], "rows": 0, "columns": 2}, "rows of 0"),
        (
            "rows_negative",
            {"values": [0.0, 1.0], "rows": -1, "columns": 2},
            "negative rows",
        ),
        (
            "columns_zero",
            {"values": [0.0, 1.0], "rows": 2, "columns": 0},
            "columns of 0",
        ),
        (
            "partial_block",
            {"values": [0.0, 1.0, 2.0], "rows": 2, "columns": 2},
            "3 of 4",
        ),
        (
            "multiple_of_rows",
            {"values": six[:4], "rows": 2, "columns": 4},
            "4 values: a multiple of the rows, not of a block of 8",
        ),
        (
            "extra_value",
            {"values": six[:5], "rows": 2, "columns": 2},
            "5 for blocks of 4",
        ),
        (
            "rows_before_columns",
            {"values": [0.0], "rows": 0, "columns": 0},
            "both bad: rows",
        ),
        (
            "columns_before_length",
            {"values": [0.0], "rows": 2, "columns": 0},
            "both bad: columns",
        ),
    ):
        err(op, cid, args, source)

doc = {
    "schema": 1,
    "suite": "interleave",
    "description": "Block interleaving (conventions: Block interleaving; ADR 0911).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "interleave.json"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(json.dumps(doc)):
        sys.exit(f"{out} is out of date: run python vectors/generators/interleave.py")
    print(f"{out} is up to date")
    sys.exit(0)
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
out.write_text(
    head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n", encoding="utf-8", newline="\n"
)
print(f"wrote {out} ({len(cases)} cases)")
