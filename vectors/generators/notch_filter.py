"""Writes vectors/cases/notch_filter.json, stdlib only.

Notch and peak filters (conventions: Notch and peak filters; ADR 0698). Expected values are the
bilinear transform s = (1/t)(1 - z^-1)/(1 + z^-1), t = tan(w0/2), of (s^2 + 1)/(s^2 + s/q + 1)
and (s/q)/(s^2 + s/q + 1), done in exact rationals at the float t and q, and normalised to
a0 = 1. That is not the sin/cos closed form the implementations use. The gains at DC and fs/2
(1 and 0) are checked exactly.

Run from the repo root: python vectors/generators/notch_filter.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import math
import pathlib
import sys
from fractions import Fraction as Fr

TOL = {"abs": 1e-13, "rel": 1e-12}
cases = []


def bilinear(p, t):
    n2, n1, n0 = p
    return [n2 + n1 * t + n0 * t * t, 2 * (n0 * t * t - n2), n2 - n1 * t + n0 * t * t]


def design(op, f, q, fs):
    t, q = Fr(math.tan(math.pi * f / fs)), Fr(q)
    num = [1, 0, 1] if op == "notch_filter" else [0, 1 / q, 0]
    b, d = bilinear([Fr(v) for v in num], t), bilinear([Fr(1), 1 / q, Fr(1)], t)
    dc, nyq = (1, 1) if op == "notch_filter" else (0, 0)
    assert sum(b) / sum(d) == dc
    assert (b[0] - b[1] + b[2]) / (d[0] - d[1] + d[2]) == nyq
    return [[float(v / d[0]) for v in b] + [1.0, float(d[1] / d[0]), float(d[2] / d[0])]]


def add(op, cid, f, q, fs, why):
    cases.append({"id": f"{op}.{cid}", "op": op,
                  "args": {"frequency": f, "q": q, "sample_rate": fs},
                  "expected": design(op, f, q, fs), "tol": TOL, "source": why})


for op in ("notch_filter", "peak_filter"):
    add(op, "mains", 50.0, 30.0, 48000.0, "50 Hz, q 30, fs 48 kHz")
    add(op, "quarter", 0.25, 0.5, 1.0, "fs/4, q 1/2: alpha = 1, so a = [1, 0, 0]")
    add(op, "wide", 0.4, 0.3, 1.0, "0.4 fs, q 0.3: a wide band near fs/2")
    add(op, "narrow", 3000.0, 200.0, 44100.0, "3 kHz, q 200, fs 44.1 kHz")
    # The design depends only on f/fs; scaling both by a power of two keeps the ratio exact.
    cases.append({"id": f"{op}.subnormal_rate", "op": op,
                  "args": {"frequency": 3 * 2.0 ** -1070, "q": 2.0, "sample_rate": 2.0 ** -1064},
                  "expected": design(op, 3.0, 2.0, 64.0), "tol": TOL,
                  "source": "the f = 3, fs = 64 design: f/fs = 3/64 exactly (pi f alone is subnormal)"})
    cases.append({"id": f"{op}.huge_rate", "op": op,
                  "args": {"frequency": 3 * 2.0 ** 1020, "q": 2.0, "sample_rate": 2.0 ** 1023},
                  "expected": design(op, 0.375, 2.0, 1.0), "tol": TOL,
                  "source": "the f = 0.375, fs = 1 design: f/fs = 3/8 exactly (2 pi f alone overflows)"})


def err(op, cid, why, **args):
    base = {"frequency": 1.0, "q": 1.0, "sample_rate": 8.0}
    base.update(args)
    cases.append({"id": f"{op}.{cid}", "op": op, "args": base,
                  "error": "invalid_argument", "source": why})


for op in ("notch_filter", "peak_filter"):
    err(op, "zero_frequency", "frequency must be above 0", frequency=0.0)
    err(op, "nyquist", "frequency must be below fs/2", frequency=4.0)
    err(op, "zero_q", "q must be positive", q=0.0)
    err(op, "huge_q", "q = 1e20: 1 - alpha rounds to 1, a pole on the unit circle", q=1e20)
    err(op, "zero_rate", "sample_rate must be positive", sample_rate=0.0)

doc = {
    "schema": 1,
    "suite": "notch_filter",
    "description": "Notch and peak filters (conventions: Notch and peak filters; ADR 0698).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "notch_filter.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/notch_filter.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
