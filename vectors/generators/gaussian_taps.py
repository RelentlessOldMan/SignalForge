"""Writes vectors/cases/gaussian_taps.json from first principles, using only the Python standard
library. It does not import NumPy or SignalForge.

- gaussian_taps: N = span * sps + 1 taps at t = (n - (N - 1)/2) / sps symbol periods,
  h(t) = exp(-(c t)^2 / 2) with c = 2 pi BT / sqrt(ln 2), scaled to unit sum (conventions: Pulse
  shaping, Gaussian taps; ADR 0863). Evaluated in 60-digit decimal. That BT is the 3 dB
  bandwidth is checked: the transform of the finely sampled pulse at f = BT symbol rates is
  1/sqrt(2) of its value at 0.

Run from the repo root: python vectors/generators/gaussian_taps.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write (numbers
within 1e-14, since C math libraries can differ in the last bit).
"""

import json
import math
import pathlib
import sys
from decimal import Decimal, getcontext

getcontext().prec = 60
cases = []

PI = Decimal("3.14159265358979323846264338327950288419716939937510582097494459230781640628620899")
LN2 = Decimal(2).ln()


def taps(bt, sps, span):
    c = 2 * PI * Decimal(bt) / LN2.sqrt()
    n = span * sps + 1
    h = []
    for i in range(n):
        t = (Decimal(i) - Decimal(n - 1) / 2) / sps
        h.append((-(c * t) ** 2 / 2).exp())
    s = sum(h)
    return [x / s for x in h]


# BT is the 3 dB bandwidth: at f = BT symbol rates the transform sum h(t) cos(2 pi f t) is
# 1/sqrt(2) of the sum at f = 0 (sampled finely and wide, the sums are the continuous integrals)
for bt in ("0.3", "0.5", "1"):
    sps = 64
    h = taps(bt, sps, 16)
    f = Decimal(bt)
    n = len(h)
    tf = sum(
        x * Decimal(math.cos(2 * math.pi * float(f) * (i - (n - 1) / 2) / sps))
        for i, x in enumerate(h)
    )
    assert abs(tf - 1 / Decimal(2).sqrt()) < Decimal("1e-12"), (bt, tf)

# by hand: sps 1, span 2 gives t = -1, 0, 1 and e = exp(-c^2/2) = exp(-2 pi^2 BT^2 / ln 2)
e = math.exp(-2 * math.pi**2 * 0.25 / math.log(2))
hand = [e / (1 + 2 * e), 1 / (1 + 2 * e), e / (1 + 2 * e)]
assert max(abs(a - float(b)) for a, b in zip(hand, taps("0.5", 1, 2))) < 1e-15


def add(cid, args, expected, source, tol=None):
    c = {"id": cid, "op": "gaussian_taps", "args": args, "expected": expected}
    if tol is not None:
        c["tol"] = tol
    c["source"] = source
    cases.append(c)


def err(cid, args, source):
    cases.append({"id": cid, "op": "gaussian_taps", "args": args, "error": "invalid_argument",
                  "source": source})


SRC = ("exp(-(c t)^2 / 2), c = 2 pi BT / sqrt(ln 2), at t = (n - (N - 1)/2) / sps, divided by "
       "the sum, in 60-digit decimal")
TOL = {"abs": 1e-15, "rel": 0}

add("gaussian_taps.by_hand", {"bt": 0.5, "samples_per_symbol": 1, "span_symbols": 2}, hand,
    "by hand: e = exp(-2 pi^2 BT^2 / ln 2), taps e, 1, e over 1 + 2e", TOL)
for name, bt, sps, span in (
    ("bt_0.3", "0.3", 4, 4),
    ("bt_0.5", "0.5", 8, 2),
    ("bt_0.25", "0.25", 2, 6),
    ("one_sample", "0.3", 1, 4),
    ("bt_1", "1", 16, 2),
    ("bt_0.01", "0.01", 2, 2),
    ("bt_1000", "1000", 2, 2),
    ("bt_1e200", "1e200", 1, 2),
):
    add(f"gaussian_taps.{name}", {"bt": float(bt), "samples_per_symbol": sps, "span_symbols": span},
        [float(x) for x in taps(bt, sps, span)], SRC, TOL)

for name, args, why in (
    ("bt_zero", {"bt": 0.0, "samples_per_symbol": 4, "span_symbols": 4}, "bt must be positive"),
    ("bt_negative", {"bt": -0.3, "samples_per_symbol": 4, "span_symbols": 4}, "bt must be positive"),
    ("bt_inf", {"bt": "inf", "samples_per_symbol": 4, "span_symbols": 4}, "bt must be finite"),
    ("bt_nan", {"bt": "nan", "samples_per_symbol": 4, "span_symbols": 4}, "bt must be finite"),
    ("bt_huge", {"bt": 1e308, "samples_per_symbol": 4, "span_symbols": 4},
     "c = 2 pi bt / sqrt(ln 2) must be finite"),
    ("sps_zero", {"bt": 0.3, "samples_per_symbol": 0, "span_symbols": 4}, "samples_per_symbol >= 1"),
    ("span_odd", {"bt": 0.3, "samples_per_symbol": 4, "span_symbols": 3}, "span_symbols even"),
    ("span_zero", {"bt": 0.3, "samples_per_symbol": 4, "span_symbols": 0}, "span_symbols >= 2"),
):
    err(f"gaussian_taps.{name}", args, why)

doc = {
    "schema": 1,
    "suite": "gaussian_taps",
    "description": "Gaussian pulse-shaping taps (conventions: Pulse shaping, Gaussian taps; ADR 0863).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "gaussian_taps.json"


def same(a, b):
    if isinstance(a, dict) and isinstance(b, dict):
        return a.keys() == b.keys() and all(same(a[k], b[k]) for k in a)
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(same(x, y) for x, y in zip(a, b))
    if isinstance(a, int | float) and isinstance(b, int | float) and not isinstance(a, bool):
        return abs(a - b) <= 1e-14 * max(1.0, abs(b))
    return a == b


if "--check" in sys.argv[1:]:
    if not same(json.loads(out.read_text(encoding="utf-8")), json.loads(json.dumps(doc))):
        sys.exit(f"{out} is out of date: run python vectors/generators/gaussian_taps.py")
    print(f"{out} is up to date")
    sys.exit(0)
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
out.write_text(head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n", encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
