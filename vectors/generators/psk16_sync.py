"""Writes vectors/cases/psk16_sync.json, stdlib only (ADR 0784).

16-PSK carrier phase from the sixteenth power, block phases unwrapped in steps of pi/8, and the
decision-directed 16-PSK carrier loop (conventions: Synchronization). It does not import NumPy
or SignalForge.

- The phase offsets are by hand: 16-PSK points at multiples of pi/8 times e^(j phi) have
  z^16 = e^(j 16 phi), so the estimate is phi moved by a multiple of pi/8 into (-pi/16, pi/16].
- The block phases are by hand the same way, each block at its own constant phase.
- The carrier loop runs the conventions' recurrence step by step with the 16-point decision
  table; the by-hand cases are checked here against the closed forms they rely on.

Run from the repo root: python vectors/generators/psk16_sync.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write (numbers
within 1e-13, since C math libraries can differ in the last bit and the loop carries that).
"""

import cmath
import json
import math
import pathlib
import sys

W = math.pi / 8


def point(p):
    return cmath.rect(1, p * W)


def C(xs):
    return {"re": [complex(z).real for z in xs], "im": [complex(z).imag for z in xs]}


# a fixed pseudo-random walk over all 16 positions
POS = [(7 * k + k * k // 3) % 16 for k in range(48)]
assert set(POS) == set(range(16))
SYMS = [point(p) for p in POS]

cases = []


def inside(phi):
    """phi moved by a multiple of pi/8 into (-pi/16, pi/16]."""
    v = phi - W * round(phi / W)
    return v + W if v <= -W / 2 else v


OFF = "16-PSK symbols times e^(j phi): z^16 = e^(j 16 phi), phase/16 modulo pi/8"
for phi, why in ((0.15, "inside (-pi/16, pi/16] = 0.19635..."), (-0.1, "inside"),
                 (0.0, "no rotation"), (0.3, "above pi/16: reported as 0.3 - pi/8"),
                 (-1.0, "-1.0 + 3 pi/8 = 0.1781 is inside")):
    exp = inside(phi)
    assert abs(exp) <= W / 2
    if phi == 0.3:
        assert abs(exp - (0.3 - W)) < 1e-15
    if phi == -1.0:
        assert abs(exp - (-1.0 + 3 * W)) < 1e-15
    cases.append({"id": f"psk16_phase_offset.{phi:.4f}", "op": "psk16_phase_offset",
                  "args": {"symbols": C([z * cmath.rect(1, phi) for z in SYMS[:24]])},
                  "expected": exp, "tol": {"abs": 1e-12, "rel": 0}, "source": f"{OFF}; {why}"})
cases.append({"id": "psk16_phase_offset.scaled", "op": "psk16_phase_offset",
              "args": {"symbols": C([z * cmath.rect(1e-150, 0.12) for z in SYMS[:16]])},
              "expected": 0.12, "tol": {"abs": 1e-12, "rel": 0},
              "source": f"{OFF}; magnitude 1e-150, whose sixteenth power would underflow unscaled"})
cases.append({"id": "psk16_phase_offset.subnormal", "op": "psk16_phase_offset",
              "args": {"symbols": {"re": [2 * 2.0**-1070], "im": [2.0**-1070]}},
              "expected": math.atan2(354144, 164833) / 16, "tol": {"abs": 1e-12, "rel": 0},
              "source": "2 + j times 2^-1070, subnormal: z^16 = 164833 + 354144j, its arg/16 "
                        "(ADR 0887)"})
cases.append({"id": "psk16_phase_offset.empty", "op": "psk16_phase_offset",
              "args": {"symbols": {"re": [], "im": []}}, "error": "invalid_argument",
              "source": "at least one symbol"})
cases.append({"id": "psk16_phase_offset.nan", "op": "psk16_phase_offset",
              "args": {"symbols": {"re": [1.0, "nan"], "im": [0.0, 0.0]}},
              "error": "invalid_argument", "source": "values must be finite"})

steps = [0.05, 0.15, 0.25, 0.35, 0.45]
z = [SYMS[k] * cmath.rect(1, steps[k // 8]) for k in range(36)]
cases.append({"id": "psk16_block_phases.steps", "op": "psk16_block_phases",
              "args": {"symbols": C(z), "block_symbols": 8}, "expected": steps,
              "tol": {"abs": 1e-12, "rel": 0},
              "source": "blocks of 8 at constant phases 0.05 to 0.45 in steps of 0.1 (the last block "
                        "4 symbols): each block's phase is its own; steps of 0.1 < pi/16, so the "
                        "unwrapped values follow the true ones past pi/16"})
z = [SYMS[k] * cmath.rect(1, 0.3 if k < 8 else 0.38) for k in range(16)]
cases.append({"id": "psk16_block_phases.start_above", "op": "psk16_block_phases",
              "args": {"symbols": C(z), "block_symbols": 8}, "expected": [0.3 - W, 0.38 - W],
              "tol": {"abs": 1e-12, "rel": 0},
              "source": "0.3 is above pi/16, so the first block is 0.3 - pi/8 and the second "
                        "follows it at 0.38 - pi/8"})
cases.append({"id": "psk16_block_phases.zero_block", "op": "psk16_block_phases",
              "args": {"symbols": C(SYMS[:4]), "block_symbols": 0}, "error": "invalid_argument",
              "source": "block_symbols must be at least 1"})
cases.append({"id": "psk16_block_phases.empty", "op": "psk16_block_phases",
              "args": {"symbols": {"re": [], "im": []}, "block_symbols": 2},
              "error": "invalid_argument", "source": "at least one symbol"})

# the decision table of the conventions: cos and sin of p pi/8 from square roots
CO, SI, R = math.sqrt(2 + math.sqrt(2)) / 2, math.sqrt(2 - math.sqrt(2)) / 2, 1 / math.sqrt(2)
FIRST = [(1.0, 0.0), (CO, SI), (R, R), (SI, CO)]
TABLE = (FIRST + [(-b, a) for a, b in FIRST] + [(-a, -b) for a, b in FIRST]
         + [(b, -a) for a, b in FIRST])
assert all(abs(complex(*TABLE[p]) - point(p)) < 1e-15 for p in range(16))


def decide(re, im):
    return TABLE[int(math.floor(math.atan2(im, re) / W + 0.5)) % 16]


def loop(z, kp, ki, phase):
    out, phases, errors = [], [], []
    phi, v = phase, 0.0
    for x in z:
        x = complex(x)
        c, s = math.cos(phi), math.sin(phi)
        re = x.real * c + x.imag * s
        im = x.imag * c - x.real * s
        dre, dim = decide(re, im)
        e = dre * im - dim * re
        out.append(complex(re, im))
        phases.append(phi)
        errors.append(e)
        v += ki * e
        phi = phi + kp * e + v
    return out, phases, errors


SRC = "the conventions recurrence run step by step with the 16-point table (this generator)"
OP = "psk16_carrier_tracking"


def add(name, z, kp, ki, phase=None, source=SRC, tol=None):
    args = {"symbols": C(z), "kp": kp, "ki": ki}
    if phase is not None:
        args["phase"] = phase
    s, p, e = loop(z, kp, ki, 0.0 if phase is None else phase)
    cases.append({"id": f"{OP}.{name}", "op": OP, "args": args,
                  "expected": {"symbols": C(s), "phases": p, "errors": e},
                  "tol": tol or {"abs": 1e-12, "rel": 0}, "source": source})
    return s, p, e


s, p, e = add("one_symbol_by_hand", [cmath.rect(1, 0.1)], 0.5, 0.1,
              source="by hand: a unit symbol at 0.1 rad decides 1 and gives e = sin(0.1); the "
              "phase used is the start", tol={"abs": 1e-15, "rel": 0})
assert abs(e[0] - math.sin(0.1)) < 1e-16 and p == [0.0]
s, p, e = add("off_axis_by_hand", [cmath.rect(2, 3 * W - 0.05)], 0.0, 0.0,
              source="by hand: magnitude 2 at 3 pi/8 - 0.05 decides e^(j 3 pi/8) and gives "
              "e = 2 sin(-0.05)", tol={"abs": 1e-15, "rel": 0})
assert abs(e[0] - 2 * math.sin(-0.05)) < 1e-15
add("static_rotation", [z * cmath.rect(1, 0.15) for z in SYMS], 0.2, 0.01)
add("frequency_offset", [z * cmath.rect(0.9, -0.05 + 0.004 * k) for k, z in enumerate(SYMS)],
    0.15, 0.005, phase=0.02)
add("ties_and_zero", [1, 1j, -1, -1j, 0, 0.5], 0.1, 0.0,
    source=SRC + "; points on the axes and at 0 test the decision")
add("empty_by_hand", [], 0.1, 0.01, source="by hand: no symbols in, none out")
for name, args, why in (("negative_ki", {"ki": -0.1}, "ki must not be negative"),
                        ("nan_kp", {"kp": "nan"}, "kp must be finite"),
                        ("infinite_phase", {"phase": "inf"}, "phase must be finite"),
                        ("nan_symbol", {"symbols": {"re": [1.0, "nan"], "im": [0.0, 0.0]}},
                         "symbols must be finite")):
    base = {"symbols": C(SYMS[:2]), "kp": 0.1, "ki": 0.01}
    cases.append({"id": f"{OP}.{name}", "op": OP, "args": base | args,
                  "error": "invalid_argument", "source": why})
# ADR 0895: a phase past the doubles, as in carrier_loop.json
z0 = cmath.rect(8, 0.15)
cases.append({"id": f"{OP}.phase_past_the_doubles", "op": OP,
              "args": {"symbols": C([z0, 1, 1]), "kp": 1e308, "ki": 1e308},
              "expected": {"symbols": {"re": [z0.real, "nan", "nan"], "im": [z0.imag, "nan", "nan"]},
                           "phases": [0.0, "inf", "nan"], "errors": [8 * math.sin(0.15), "nan", "nan"]},
              "tol": {"abs": 1e-14, "rel": 1e-14},
              "source": "by hand: 8 e^(0.15j) decides 1, so e = 8 sin 0.15; phi = 2e308 e overflows "
              "to inf, cos and sin of it are NaN, then phi = inf + NaN is NaN (ADR 0895)"})

doc = {
    "schema": 1,
    "suite": "psk16_sync",
    "description": "16-PSK carrier phase, block phases and carrier loop (conventions: "
                   "Synchronization; ADR 0784).",
    "cases": cases,
}


def close(a, b):
    if isinstance(a, dict):
        return a.keys() == b.keys() and all(close(a[k], b[k]) for k in a)
    if isinstance(a, list):
        return len(a) == len(b) and all(close(x, y) for x, y in zip(a, b))
    if isinstance(a, float) and isinstance(b, float):
        return abs(a - b) <= 1e-13
    return a == b


out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "psk16_sync.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if not close(json.loads(out.read_text(encoding="utf-8")), json.loads(text)):
        sys.exit(f"{out} is out of date: run python vectors/generators/psk16_sync.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
