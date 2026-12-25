"""Writes vectors/cases/sync_block_scale.json, stdlib only (ADR 0966).

The QPSK, 8-PSK and 16-PSK block phases scale each block by its own power of two (conventions:
Synchronization), so a block far below another keeps its phase. It does not import NumPy or
SignalForge.

- Each block here is one symbol, so its phase is by hand: a symbol at angle theta (atan2 of its
  stored parts) gives theta moved by a multiple of 2 pi / M into (-pi/M, pi/M] for M-PSK's M-th
  power (QPSK's estimate is arg(-z^4) / 4, so theta + pi/4 there), then unwrapped against the
  block before, half to even, as the conventions say.

Run from the repo root: python vectors/generators/sync_block_scale.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write (numbers
within 1e-15).
"""

import cmath
import json
import math
import pathlib
import sys

cases = []


def wrap(x, step):
    """x moved by a multiple of step into (-step/2, step/2]."""
    y = x - step * round(x / step)
    return y + step if y <= -step / 2 else y - step if y > step / 2 else y


def phases(symbols, m):
    step = 2 * math.pi / m
    # QPSK's estimate is arg(-sum z^4) / 4, theta + pi/4 moved by a multiple of pi/2
    offset = math.pi / 4 if m == 4 else 0.0
    out = []
    for z in symbols:
        theta = wrap(math.atan2(z.imag, z.real) + offset, step)
        if out:
            theta += step * round((out[-1] - theta) / step)
        out.append(theta)
    return out


def add(cid, symbols, why, tol=1e-14):
    for m, op in ((4, "qpsk_block_phases"), (8, "psk8_block_phases"), (16, "psk16_block_phases")):
        cases.append({"id": f"{op}.{cid}", "op": op,
                      "args": {"symbols": {"re": [z.real for z in symbols],
                                           "im": [z.imag for z in symbols]},
                               "block_symbols": 1},
                      "expected": phases(symbols, m), "tol": {"abs": tol, "rel": 0},
                      "source": why})


big_small = [complex(1e300, 0.0), 1e-300 * cmath.rect(1, 0.3)]
add("far_below_another_block", big_small,
    "blocks of one symbol, 1e300 and 1e-300 e^(0.3j): the second block's phase is its own, "
    "0.3 moved by the constellation's step and unwrapped (QPSK 0.3 - pi/4 + pi/2 against pi/4); "
    "scaled with the first block it flushed to 0 (ADR 0966)")
assert abs(cases[-3]["expected"][1] - (0.3 - math.pi / 4 + math.pi / 2)) < 1e-15
assert abs(cases[-2]["expected"][1] - 0.3) < 1e-15
assert abs(cases[-1]["expected"][1] - (0.3 - math.pi / 8)) < 1e-15
add("subnormal_after_a_normal_block", [complex(1.0, 0.0), 1e-310 * cmath.rect(1, 0.1)],
    "blocks of one symbol, 1 and a subnormal 1e-310 e^(0.1j): the second block's phase from "
    "atan2 of its stored parts; scaled with the first block it lost bits (ADR 0966)")

doc = {
    "schema": 1,
    "suite": "sync_block_scale",
    "description": "PSK block phases with blocks far apart in scale (conventions: "
                   "Synchronization; ADR 0966).",
    "cases": cases,
}


def close(a, b):
    if isinstance(a, dict):
        return a.keys() == b.keys() and all(close(a[k], b[k]) for k in a)
    if isinstance(a, list):
        return len(a) == len(b) and all(close(x, y) for x, y in zip(a, b))
    if isinstance(a, float) and isinstance(b, float):
        return abs(a - b) <= 1e-15 * max(1.0, abs(a))
    return a == b


out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "sync_block_scale.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if not close(json.loads(out.read_text(encoding="utf-8")), json.loads(text)):
        sys.exit(f"{out} is out of date: run python vectors/generators/sync_block_scale.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
