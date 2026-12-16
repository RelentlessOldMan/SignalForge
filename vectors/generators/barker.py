"""Writes vectors/cases/barker.json from first principles, using only the Python standard library.
It does not import NumPy or SignalForge.

- barker_code: the Barker sequence of each length 2, 3, 4, 5, 7, 11, 13 (conventions: Barker codes;
  ADR 0913), as +1 and -1, starting with +1.

The table is the published one. This script checks it independently by brute force: it searches all
2^n sequences of +1 and -1 for n up to 13, keeps those whose aperiodic autocorrelation sidelobes are
all at most 1 in magnitude, and asserts that such sequences exist for exactly the seven lengths and
that each table entry is one of them.

Run from the repo root: python vectors/generators/barker.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import pathlib
import sys

TABLE = {
    2: [1, -1],
    3: [1, 1, -1],
    4: [1, 1, -1, 1],
    5: [1, 1, 1, -1, 1],
    7: [1, 1, 1, -1, -1, 1, -1],
    11: [1, 1, 1, -1, -1, -1, 1, -1, -1, 1, -1],
    13: [1, 1, 1, 1, 1, -1, -1, 1, 1, -1, 1, -1, 1],
}


def sidelobes(s):
    n = len(s)
    return [sum(s[i] * s[i + k] for i in range(n - k)) for k in range(1, n)]


found = {}
for n in range(2, 14):
    for code in range(1 << n):
        s = [1 if code >> (n - 1 - i) & 1 else -1 for i in range(n)]
        if all(abs(c) <= 1 for c in sidelobes(s)):
            found.setdefault(n, []).append(s)
assert sorted(found) == sorted(TABLE)
for n, s in TABLE.items():
    assert s in found[n] and s[0] == 1

cases = []
for n, s in TABLE.items():
    cases.append(
        {
            "id": f"barker_code.n{n}",
            "op": "barker_code",
            "args": {"length": n},
            "expected": s,
            "tol": {"abs": 0, "rel": 0},
            "source": f"Barker table; sidelobes at most 1 checked by brute force over all 2^{n}",
        }
    )
for n in (0, 1, 6, 8, 9, 10, 12, 14, -2):
    why = "no sequence of this length has all sidelobes at most 1"
    if n < 2:
        why = "too short"
    elif n > 13:
        why = "longer than 13: none known, and none of odd length exists"
    cases.append(
        {
            "id": f"barker_code.bad_{n}".replace("-", "minus"),
            "op": "barker_code",
            "args": {"length": n},
            "error": "invalid_argument",
            "source": why,
        }
    )

doc = {
    "schema": 1,
    "suite": "barker",
    "description": "Barker codes (conventions: Barker codes; ADR 0913).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "barker.json"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(json.dumps(doc)):
        sys.exit(f"{out} is out of date: run python vectors/generators/barker.py")
    print(f"{out} is up to date")
    sys.exit(0)
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
out.write_text(
    head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n", encoding="utf-8", newline="\n"
)
print(f"wrote {out} ({len(cases)} cases)")
