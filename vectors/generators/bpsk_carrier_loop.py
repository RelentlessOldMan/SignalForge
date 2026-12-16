"""Writes vectors/cases/bpsk_carrier_loop.json, stdlib only (ADR 0923).

The decision-directed BPSK carrier loop (conventions: Synchronization, Tracking loops): the
shared carrier-loop recurrence with the decision d = sgn(r.re) (+1 at 0), so the detector is
e = sgn(r.re) r.im. It does not import NumPy or SignalForge.

- One-symbol and tie cases are by hand: e is the corrected symbol's imaginary part, its sign
  flipped when the real part is negative.
- Noise-free symbols with a static rotation theta and ki = 0 follow
  phi[k+1] = phi[k] + kp A sin(theta - phi[k]); that case is checked here against the
  recurrence written that way.
- The rest run the conventions' recurrence step by step.

Run from the repo root: python vectors/generators/bpsk_carrier_loop.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write (numbers
within 1e-13, since C math libraries can differ in the last bit and the loop carries that).
"""

import cmath
import json
import math
import pathlib
import sys

cases = []


def C(xs):
    xs = [complex(x) for x in xs]
    return {"re": [x.real for x in xs], "im": [x.imag for x in xs]}


def loop(z, kp, ki, phase):
    out, phases, errors = [], [], []
    phi, v = phase, 0.0
    for x in z:
        x = complex(x)
        c, s = math.cos(phi), math.sin(phi)
        re = x.real * c + x.imag * s
        im = x.imag * c - x.real * s
        dre, dim = (1.0 if re >= 0 else -1.0), 0.0
        e = dre * im - dim * re
        out.append(complex(re, im))
        phases.append(phi)
        errors.append(e)
        v += ki * e
        phi = phi + kp * e + v
    return out, phases, errors


SRC = "the conventions recurrence run step by step with d = sgn(r.re) (this generator)"
OP = "bpsk_carrier_tracking"


def add(name, z, kp, ki, phase=None, source=SRC, tol=None):
    args = {"symbols": C(z), "kp": kp, "ki": ki}
    if phase is not None:
        args["phase"] = phase
    s, p, e = loop(z, kp, ki, 0.0 if phase is None else phase)
    cases.append(
        {
            "id": f"{OP}.{name}",
            "op": OP,
            "args": args,
            "expected": {"symbols": C(s), "phases": p, "errors": e},
            "tol": tol or {"abs": 1e-12, "rel": 0},
            "source": source,
        }
    )
    return s, p, e


BITS = [(37 * k * k + 11 * k + 5) % 7 < 3 for k in range(80)]
SYMS = [1.0 if b else -1.0 for b in BITS]

s, p, e = add(
    "one_symbol_by_hand",
    [cmath.rect(-2, 0.1)],
    0.5,
    0.1,
    source="by hand: -2 e^(0.1j) has a negative real part, so d = -1 and e = -(-2 sin 0.1) = "
    "2 sin 0.1; the phase used is the start",
    tol={"abs": 1e-15, "rel": 0},
)
assert abs(e[0] - 2 * math.sin(0.1)) < 1e-15 and p == [0.0]
s, p, e = add(
    "two_symbols_by_hand",
    [cmath.rect(1, 0.2), cmath.rect(1, 0.2)],
    0.5,
    0.0,
    source="by hand: e0 = sin 0.2, phi1 = 0.5 sin 0.2, e1 = sin(0.2 - 0.5 sin 0.2)",
    tol={"abs": 1e-15, "rel": 0},
)
assert abs(p[1] - 0.5 * math.sin(0.2)) < 1e-16
assert abs(e[1] - math.sin(0.2 - 0.5 * math.sin(0.2))) < 1e-15
theta, kp, amp = 0.4, 0.3, 1.5
s, p, e = add("static_rotation", [amp * b * cmath.rect(1, theta) for b in SYMS], kp, 0.0)
phi = 0.0
for k in range(len(SYMS)):
    assert abs(p[k] - phi) < 1e-12, k
    phi += kp * amp * math.sin(theta - phi)
add(
    "frequency_offset",
    [b * cmath.rect(0.8, -0.1 + 0.01 * k) for k, b in enumerate(SYMS)],
    0.2,
    0.01,
    phase=0.05,
)
add(
    "near_pi",
    [b * cmath.rect(1, math.pi - 0.3) for b in SYMS[:40]],
    0.25,
    0.0,
    source=SRC + "; a rotation near pi locks to -0.3, a multiple of pi away",
)
add(
    "ties_and_zero",
    [1j, -1j, 0, 0.5, -0.5, 2j],
    0.1,
    0.0,
    source=SRC + "; a real part of 0 decides +1",
)
add("empty_by_hand", [], 0.1, 0.01, source="by hand: no symbols in, none out")
for name, args, why in (
    ("negative_kp", {"kp": -0.1}, "kp must not be negative"),
    ("negative_ki", {"ki": -0.1}, "ki must not be negative"),
    ("nan_kp", {"kp": "nan"}, "kp must be finite"),
    ("infinite_ki", {"ki": "inf"}, "ki must be finite"),
    ("infinite_phase", {"phase": "inf"}, "phase must be finite"),
    (
        "nan_symbol",
        {"symbols": {"re": [1.0, "nan"], "im": [0.0, 0.0]}},
        "symbols must be finite",
    ),
):
    base = {"symbols": C(SYMS[:2]), "kp": 0.1, "ki": 0.01}
    cases.append(
        {
            "id": f"{OP}.{name}",
            "op": OP,
            "args": base | args,
            "error": "invalid_argument",
            "source": why,
        }
    )
# ADR 0895: a phase past the doubles, as in carrier_loop.json
z0 = cmath.rect(8, 0.15)
cases.append(
    {
        "id": f"{OP}.phase_past_the_doubles",
        "op": OP,
        "args": {"symbols": C([z0, 1, 1]), "kp": 1e308, "ki": 1e308},
        "expected": {
            "symbols": {"re": [z0.real, "nan", "nan"], "im": [z0.imag, "nan", "nan"]},
            "phases": [0.0, "inf", "nan"],
            "errors": [8 * math.sin(0.15), "nan", "nan"],
        },
        "tol": {"abs": 1e-14, "rel": 1e-14},
        "source": "by hand: 8 e^(0.15j) decides +1, so e = 8 sin 0.15; phi = 2e308 e overflows "
        "to inf, cos and sin of it are NaN, then phi = inf + NaN is NaN (ADR 0895)",
    }
)

doc = {
    "schema": 1,
    "suite": "bpsk_carrier_loop",
    "description": "BPSK carrier loop (conventions: Synchronization, Tracking loops; ADR 0923).",
    "cases": cases,
}


def close(a, b):
    if isinstance(a, dict):
        return a.keys() == b.keys() and all(close(a[k], b[k]) for k in a)
    if isinstance(a, list):
        return len(a) == len(b) and all(close(x, y) for x, y in zip(a, b, strict=False))
    if isinstance(a, float) and isinstance(b, float):
        return abs(a - b) <= 1e-13
    return a == b


out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "bpsk_carrier_loop.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if not close(json.loads(out.read_text(encoding="utf-8")), json.loads(text)):
        sys.exit(f"{out} is out of date: run python vectors/generators/bpsk_carrier_loop.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
