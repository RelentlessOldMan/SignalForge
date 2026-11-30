"""Writes vectors/cases/johnson_zimmer_index.json, stdlib only.

The Johnson-Zimmer index (conventions: The Johnson-Zimmer index; ADR 0645): the sums of the
squared distances and of their squares with fractions.

Run from the repo root: python vectors/generators/johnson_zimmer_index.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import pathlib
import random
import sys
from fractions import Fraction as Fr

TOL = {"abs": 1e-14, "rel": 1e-14}
cases = []


def add(cid, u, why):
    x = [Fr(d) ** 2 for d in u]
    v = (len(u) + 1) * sum(d * d for d in x) / sum(x) ** 2
    cases.append(
        {
            "id": f"johnson_zimmer_index.{cid}",
            "op": "johnson_zimmer_index",
            "args": {"point_distances": u},
            "expected": float(v) + 0.0,
            "tol": TOL,
            "source": why,
        }
    )
    return v


assert add("single", [2.5], "one distance: (n + 1) * 1 = 2") == 2
assert add("equal", [3.0, 3.0, 3.0], "all equal, the least: (n + 1)/n = 4/3") == Fr(
    4, 3
)
assert add("one_nonzero", [0.0, 0.0, 0.0, 4.0], "one above 0, the most: n + 1 = 5") == 5
assert add("two", [1.0, 3.0], "squares 1 and 9: 3 * 82/100 = 123/50") == Fr(123, 50)
assert add("three", [1.0, 2.0, 3.0], "squares 1, 4, 9: 4 * 98/196 = 2") == 2
assert add("huge", [1e300, 3e300], "the fourth powers would overflow: 123/50") == Fr(
    123, 50
)
assert add(
    "tiny", [5e-324, 1e-323], "the smallest doubles, 1 and 2 of them: 3 * 17/25 = 51/25"
) == Fr(51, 25)
rng = random.Random(645)
add(
    "random",
    [rng.uniform(0.0, 2.0) for _ in range(25)],
    "25 distances from random.Random(645).uniform(0, 2)",
)


def err(cid, why, u):
    cases.append(
        {
            "id": f"johnson_zimmer_index.{cid}",
            "op": "johnson_zimmer_index",
            "args": {"point_distances": u},
            "error": "invalid_argument",
            "source": why,
        }
    )


err("empty", "there must be a distance above 0", [])
err("all_zero", "there must be a distance above 0", [0.0, 0.0])
err("negative", "distances must be at least 0", [1.0, -0.5])

doc = {
    "schema": 1,
    "suite": "johnson_zimmer_index",
    "description": "The Johnson-Zimmer index (conventions: The Johnson-Zimmer index; ADR 0645).",
    "cases": cases,
}
out = (
    pathlib.Path(__file__).resolve().parents[1] / "cases" / "johnson_zimmer_index.json"
)
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(
            f"{out} is out of date: run python vectors/generators/johnson_zimmer_index.py"
        )
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
