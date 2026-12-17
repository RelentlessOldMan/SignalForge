"""Writes vectors/cases/time_varying_multipath.json, stdlib only (ADR 0933).

A time-varying tapped delay line (conventions: Channel, Multipath):

    y[n] = sum_i gains[i][n] x[n - delays[i]],  x[m] = 0 for m < 0,

one row of gains per path, each as long as the samples, the gain taken at the output sample n,
the paths summed in the order given. It does not import NumPy or SignalForge.

Run from the repo root: python vectors/generators/time_varying_multipath.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write (numbers
within 1e-13, since C math libraries can differ in the last bit).
"""

import json
import math
import pathlib
import sys

cases = []
SRC = "the conventions formula, evaluated sample by sample (this generator)"
TOL = {"abs": 1e-12, "rel": 1e-12}
EXACT = {"abs": 0, "rel": 0}


def tdl(x, delays, gains):
    y = [0j] * len(x)
    for d, row in zip(delays, gains, strict=True):
        for n in range(d, len(x)):
            y[n] += row[n] * x[n - d]
    return y


def cx(v):
    return {"re": [z.real for z in v], "im": [z.imag for z in v]}


def add(name, x, delays, gains, expected=None, source=SRC, tol=TOL):
    got = tdl(x, delays, gains)
    if expected is not None:
        assert got == expected, (name, got, expected)
    cases.append({"id": f"time_varying_multipath.{name}", "op": "time_varying_multipath",
                  "args": {"samples": cx(x), "delays": delays, "gains": [cx(r) for r in gains]},
                  "expected": cx(got if expected is None else expected),
                  "tol": tol, "source": source})  # fmt: skip


def bad(name, why, x, delays, gains):
    cases.append({"id": f"time_varying_multipath.{name}", "op": "time_varying_multipath",
                  "args": {"samples": cx(x), "delays": delays, "gains": gains},
                  "error": "invalid_argument", "source": why})  # fmt: skip


X4 = [1 + 0j, 2 + 0j, 3 + 0j, 4 + 0j]
add("constant_rows_by_hand", X4, [0, 1], [[1 + 0j] * 4, [0.5j] * 4],
    expected=[1 + 0j, 2 + 0.5j, 3 + 1j, 4 + 1.5j], tol=EXACT,
    source="by hand: constant rows are the static line, x[n] + 0.5j x[n-1]")  # fmt: skip
add("one_path_by_hand", X4, [0], [[1j, -1 + 0j, 0.5 + 0j, 2 - 1j]],
    expected=[1j, -2 + 0j, 1.5 + 0j, 8 - 4j], tol=EXACT,
    source="by hand: delay 0 multiplies sample by sample")  # fmt: skip
add("gain_at_output_by_hand", X4, [2], [[5 + 0j, 6 + 0j, 7 + 0j, 8 + 0j]],
    expected=[0j, 0j, 7 + 0j, 16 + 0j], tol=EXACT,
    source="by hand: y[2] = g[2] x[0], y[3] = g[3] x[1]; the first two gains meet only "
    "zeros")  # fmt: skip
add("repeated_delay_adds_by_hand", X4, [1, 1], [[1 + 0j] * 4, [0, 1j, 2j, 3j]],
    expected=[0j, 1 + 1j, 2 + 4j, 3 + 9j], tol=EXACT,
    source="by hand: two paths at delay 1 add their gains")  # fmt: skip
add("delay_past_end_by_hand", X4, [4, 0], [[9 + 0j] * 4, [1 + 0j] * 4], expected=X4,
    tol=EXACT, source="by hand: a delay of N or more contributes nothing")  # fmt: skip
add("empty_by_hand", [], [0, 3], [[], []], expected=[], tol=EXACT,
    source="by hand: no samples in, none out")  # fmt: skip

N = 30
X = [complex(math.cos(0.4 * n), math.sin(0.9 * n) - 0.2) for n in range(N)]
G = [[complex(math.cos(0.1 * n + i), 0.3 * math.sin(0.05 * n * (i + 1))) for n in range(N)]
     for i in range(3)]  # fmt: skip
add("three_paths", X, [0, 2, 5], G)
add("unordered_delays", X, [7, 0, 3], [G[2], G[0], G[1]])

ROWS = [cx([1 + 0j, 1j])]
bad("no_paths", "delays needs at least one path", [1 + 0j, 1j], [], [])
bad("negative_delay", "delays must not be negative", [1 + 0j, 1j], [-1], ROWS)
bad("too_few_rows", "one row of gains per delay", [1 + 0j, 1j], [0, 1], ROWS)
bad("short_row", "each row as long as the samples", [1 + 0j, 1j], [0], [cx([1 + 0j])])
bad("ragged_rows", "each row as long as the samples", [1 + 0j, 1j], [0, 1],
    [cx([1 + 0j, 1j]), cx([1 + 0j])])  # fmt: skip
bad("nan_gain", "gains must be finite", [1 + 0j, 1j], [0],
    [{"re": [1.0, "nan"], "im": [0.0, 0.0]}])  # fmt: skip
bad("infinite_gain", "gains must be finite", [1 + 0j, 1j], [0],
    [{"re": [1.0, 0.0], "im": [0.0, "inf"]}])  # fmt: skip

doc = {
    "schema": 1,
    "suite": "time_varying_multipath",
    "description": "Time-varying tapped delay line, one gain per path and output sample "
    "(conventions: Channel, Multipath; ADR 0933).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "time_varying_multipath.json"


def same(p, q):
    if isinstance(p, dict) and isinstance(q, dict):
        return p.keys() == q.keys() and all(same(p[k], q[k]) for k in p)
    if isinstance(p, list) and isinstance(q, list):
        return len(p) == len(q) and all(same(x, y) for x, y in zip(p, q, strict=False))
    if isinstance(p, int | float) and isinstance(q, int | float) and not isinstance(p, bool):
        return abs(p - q) <= 1e-13 * max(1.0, abs(q))
    return p == q


if "--check" in sys.argv[1:]:
    if not same(json.loads(out.read_text(encoding="utf-8")), json.loads(json.dumps(doc))):
        sys.exit(f"{out} is out of date: run python vectors/generators/time_varying_multipath.py")
    print(f"{out} is up to date")
    sys.exit(0)
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
out.write_text(head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n", encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
