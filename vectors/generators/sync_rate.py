"""Writes vectors/cases/sync_rate.json, stdlib only (ADR 0967).

The frequency offset estimators at a symbol rate near the largest double (conventions:
Synchronization): the offset is at most Rs/8 (QPSK) or Rs/(2p), so it is finite, and the
estimators return it. It does not import NumPy or SignalForge.

- The symbols are z_k = e^(j(pi/4 + 0.7 k)), k = 0 ... 7. Their fourth powers are
  e^(j(pi + 2.8 k)), so every lag-1 product is e^(2.8 j), arg S = 2.8 (to the rounding of the
  stored symbols), and the QPSK offset is 2.8 Rs / (8 pi), with pi to 40 digits here.
- The power-spectrum estimate at p = 4 is the frequency of the tone e^(j 2.8 k), 2.8 / (2 pi)
  cycles per symbol, divided by 4: 2.8 Rs / (8 pi) too.

Run from the repo root: python vectors/generators/sync_rate.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import cmath
import json
import math
import pathlib
import sys
from decimal import Decimal, getcontext

getcontext().prec = 50
PI = Decimal("3.141592653589793238462643383279502884197")

cases = []
z = [cmath.rect(1, math.pi / 4 + 0.7 * k) for k in range(8)]
symbols = {"re": [c.real for c in z], "im": [c.imag for c in z]}
for rate, name in ((1e308, "huge_symbol_rate"), (1.7976931348623157e308, "largest_symbol_rate")):
    expected = float(Decimal("2.8") * Decimal(rate) / (8 * PI))
    assert math.isfinite(expected) and expected < rate / 8
    cases.append({"id": f"qpsk_frequency_offset.{name}", "op": "qpsk_frequency_offset",
                  "args": {"symbols": symbols, "symbol_rate": rate},
                  "expected": expected, "tol": {"abs": 0, "rel": 1e-14},
                  "source": "QPSK symbols e^(j(pi/4 + 0.7k)), k = 0..7: arg S = 2.8, offset "
                            "2.8 Rs / (8 pi), finite though arg S * Rs is past the doubles "
                            "(ADR 0967)"})
    cases.append({"id": f"power_frequency_offset.{name}", "op": "power_frequency_offset",
                  "args": {"symbols": symbols, "symbol_rate": rate, "power": 4},
                  "expected": expected, "tol": {"abs": 0, "rel": 1e-12},
                  "source": "the same symbols: z^4 is a tone at 2.8 / (2 pi) cycles per symbol, "
                            "offset 2.8 Rs / (8 pi) (ADR 0967)"})

doc = {
    "schema": 1,
    "suite": "sync_rate",
    "description": "Frequency offset estimators at a symbol rate near the largest double "
                   "(conventions: Synchronization; ADR 0967).",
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


out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "sync_rate.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if not close(json.loads(out.read_text(encoding="utf-8")), json.loads(text)):
        sys.exit(f"{out} is out of date: run python vectors/generators/sync_rate.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
