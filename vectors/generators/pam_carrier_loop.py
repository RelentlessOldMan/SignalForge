"""Writes vectors/cases/pam_carrier_loop.json, stdlib only (ADR 0940).

The decision-directed 4-PAM and 8-PAM carrier loops (conventions: Synchronization, Tracking
loops): the shared carrier-loop recurrence with the decision d = (level(r.re), 0), the level
the hard demapper's bits map to, so the detector is e = level(r.re) r.im. It does not import
NumPy or SignalForge.

- One-symbol and tie cases are by hand: e is the corrected symbol's imaginary part times the
  level its real part decides.
- Noise-free symbols on their own level with a static rotation theta and ki = 0 follow
  phi[k+1] = phi[k] + kp |s|^2 sin(theta - phi[k]); that case is checked here against the
  recurrence written that way.
- The rest run the conventions' recurrence step by step.

Run from the repo root: python vectors/generators/pam_carrier_loop.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write (numbers
within 1e-13, since C math libraries can differ in the last bit and the loop carries that).
"""

import cmath
import json
import math
import pathlib
import sys

cases = []
R5, R21 = math.sqrt(5.0), math.sqrt(21.0)


def C(xs):
    xs = [complex(x) for x in xs]
    return {"re": [x.real for x in xs], "im": [x.imag for x in xs]}


def pam4_level(v):
    # pam4_demap_hard's bits: v < 0, |v| < 2/sqrt5; pam4_map's level (1 - 2 b0)(3 - 2 b1)/sqrt5
    m = 1.0 if abs(v) < 2.0 / R5 else 3.0
    return (-m if v < 0 else m) * (1.0 / R5)


def pam8_level(v):
    # pam8_demap_hard's bits: v < 0, a < T4, T2 < a < T6; the level 4 + (1 - 2 b)(3 - 2 c)
    a = abs(v)
    m = 4.0 + (-1.0 if a < 4.0 / R21 else 1.0) * (
        1.0 if 2.0 / R21 < a < 6.0 / R21 else 3.0
    )
    return (-m if v < 0 else m) * (1.0 / R21)


LEVEL = {"pam4": pam4_level, "pam8": pam8_level}


def loop(z, kp, ki, phase, level):
    out, phases, errors = [], [], []
    phi, v = phase, 0.0
    for x in z:
        x = complex(x)
        c, s = math.cos(phi), math.sin(phi)
        re = x.real * c + x.imag * s
        im = x.imag * c - x.real * s
        e = level(re) * im
        out.append(complex(re, im))
        phases.append(phi)
        errors.append(e)
        v += ki * e
        phi = phi + kp * e + v
    return out, phases, errors


SRC = (
    "the conventions recurrence run step by step with d = level(r.re) (this generator)"
)


def add(kind, name, z, kp, ki, phase=None, source=SRC, tol=None):
    op = f"{kind}_carrier_tracking"
    args = {"symbols": C(z), "kp": kp, "ki": ki}
    if phase is not None:
        args["phase"] = phase
    s, p, e = loop(z, kp, ki, 0.0 if phase is None else phase, LEVEL[kind])
    cases.append({"id": f"{op}.{name}", "op": op, "args": args,
                  "expected": {"symbols": C(s), "phases": p, "errors": e},
                  "tol": tol or {"abs": 1e-12, "rel": 0}, "source": source})  # fmt: skip
    return s, p, e


IDX = [(37 * k * k + 11 * k + 5) % 8 for k in range(80)]
P4 = [(2 * (i % 4) - 3) / R5 for i in IDX]
P8 = [(2 * i - 7) / R21 for i in IDX]
H = {"abs": 1e-15, "rel": 0}

# 4-PAM
s, p, e = add("pam4", "one_symbol_by_hand", [cmath.rect(-0.5, 0.1)], 0.5, 0.1,
              source="by hand: -0.5 e^(0.1j) has real part -0.5 cos 0.1, |.| < 2/sqrt5 = 0.894, "
              "so the level is -1/sqrt5 and e = -1/sqrt5 * (-0.5 sin 0.1)", tol=H)  # fmt: skip
assert abs(e[0] - 0.5 * math.sin(0.1) / R5) < 1e-16
s, p, e = add("pam4", "outer_by_hand", [complex(1.2, 0.3)], 0.5, 0.0,
              source="by hand: 1.2 > 2/sqrt5, the level is 3/sqrt5 and e = 0.9/sqrt5", tol=H)  # fmt: skip
assert abs(e[0] - 0.9 / R5) < 1e-16
theta, kp = 0.3, 0.2
s, p, e = add(
    "pam4", "static_rotation", [x * cmath.rect(1, theta) for x in P4], kp, 0.0
)
phi = 0.0
for k, x in enumerate(P4):
    assert abs(p[k] - phi) < 1e-12, k
    phi += kp * x * x * math.sin(theta - phi)
add("pam4", "frequency_offset", [x * cmath.rect(1, -0.05 + 0.004 * k) for k, x in enumerate(P4)],
    0.1, 0.004, phase=0.02)  # fmt: skip
add("pam4", "near_pi", [x * cmath.rect(1, math.pi - 0.2) for x in P4[:40]], 0.25, 0.0,
    source=SRC + "; a rotation near pi locks to -0.2, a multiple of pi away")  # fmt: skip
add("pam4", "ties_and_zero", [1j, -1j, 0, 2 / R5 + 0.5j, -2 / R5 + 0.5j, -0.0 + 0.25j], 0.0, 0.0,
    source=SRC + "; with kp = ki = 0 the phase stays 0, so each real part reaches the decision "
    "exactly as given (-0.0 comes out of the rotation as +0): 0 decides 1/sqrt5 and 2/sqrt5 "
    "decides the outer level, as pam4_demap_hard")  # fmt: skip
add("pam4", "empty_by_hand", [], 0.1, 0.01, source="by hand: no symbols in, none out")

# 8-PAM
s, p, e = add("pam8", "one_symbol_by_hand", [complex(-0.7, 0.2)], 0.5, 0.1,
              source="by hand: |-0.7| lies between T4 = 4/sqrt21 = 0.873 and T2 = 0.436, past "
              "T2 and under T6, so the level is -(4 - 1)/sqrt21 = -3/sqrt21 and e = -0.6/sqrt21",
              tol=H)  # fmt: skip
assert abs(e[0] + 0.6 / R21) < 1e-16
s, p, e = add("pam8", "outer_by_hand", [complex(1.5, -0.1)], 0.5, 0.0,
              source="by hand: 1.5 > T6 = 6/sqrt21 = 1.309, the level is 7/sqrt21 and "
              "e = -0.7/sqrt21", tol=H)  # fmt: skip
assert abs(e[0] + 0.7 / R21) < 1e-16
theta, kp = 0.15, 0.2
s, p, e = add(
    "pam8", "static_rotation", [x * cmath.rect(1, theta) for x in P8], kp, 0.0
)
phi = 0.0
for k, x in enumerate(P8):
    assert abs(p[k] - phi) < 1e-12, k
    phi += kp * x * x * math.sin(theta - phi)
add("pam8", "frequency_offset", [x * cmath.rect(1, -0.03 + 0.002 * k) for k, x in enumerate(P8)],
    0.1, 0.004, phase=0.01)  # fmt: skip
add("pam8", "near_pi", [x * cmath.rect(1, math.pi - 0.1) for x in P8[:40]], 0.25, 0.0,
    source=SRC + "; a rotation near pi locks to -0.1, a multiple of pi away")  # fmt: skip
add("pam8", "ties_and_zero",
    [1j, 0, 2 / R21 + 0.5j, 4 / R21 + 0.5j, 6 / R21 + 0.5j, -6 / R21 + 0.5j, -0.0 + 0.25j, 0.44 + 0.5j],
    0.0, 0.0, source=SRC + "; with kp = ki = 0 the phase stays 0, so each real part reaches the "
    "decision exactly as given: 0 decides 1/sqrt21, T2 decides 1, T4 decides 5 and T6 decides 7, "
    "as pam8_demap_hard; 0.44, just past T2 = 0.4364, decides 3")  # fmt: skip
add("pam8", "empty_by_hand", [], 0.1, 0.01, source="by hand: no symbols in, none out")

for kind in ("pam4", "pam8"):
    op = f"{kind}_carrier_tracking"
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
        base = {"symbols": C([0.5, -0.5]), "kp": 0.1, "ki": 0.01}
        cases.append({"id": f"{op}.{name}", "op": op, "args": base | args,
                      "error": "invalid_argument", "source": why})  # fmt: skip

doc = {
    "schema": 1,
    "suite": "pam_carrier_loop",
    "description": "4-PAM and 8-PAM carrier loops (conventions: Synchronization, Tracking loops; "
    "ADR 0940).",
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


out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "pam_carrier_loop.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if not close(json.loads(out.read_text(encoding="utf-8")), json.loads(text)):
        sys.exit(
            f"{out} is out of date: run python vectors/generators/pam_carrier_loop.py"
        )
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
