"""Writes vectors/cases/modified_rapp.json by hand arithmetic, using only the Python standard library.

It does not import NumPy or SignalForge. Each expected sample is the model's formula at that
sample's amplitude r = |x| (conventions: Channel, Amplifier models, Modified Rapp; ADR 0795):
Rapp's amplitude A(r) = g r/(1 + (g r/A_sat)^(2p))^(1/(2p)) and the phase
Phi(r) = a r^q/(1 + (r/b)^q), y = (x/r) A(r) e^{j Phi(r)}, both in that direct form; a drive of
1e300 by the limits A_sat and a b^q.

Run from the repo root: python vectors/generators/modified_rapp.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import cmath
import json
import math
import pathlib
import sys

OP = "modified_rapp_amplifier"
TOL = {"abs": 1e-13, "rel": 1e-12}
NAMES = ("gain", "saturation", "smoothness", "phase_scale", "phase_saturation", "phase_power")
# a set of the kind published for 60 GHz amplifiers, its -345 degrees in radians
PUBLISHED = (4.65, 0.58, 0.81, math.radians(-345.0), 0.17, 4.0)


def cx(values):
    return {"re": [complex(v).real for v in values], "im": [complex(v).imag for v in values]}


def model(x, g, a_sat, p, a, b, q):
    r = abs(x)
    if r == 0:
        return 0j
    if r > 1e200:  # the limits: A -> A_sat, Phi -> a b^q
        return x / r * a_sat * cmath.exp(1j * a * b**q)
    amp = g * r / (1 + (g * r / a_sat) ** (2 * p)) ** (1 / (2 * p))
    phi = a * r**q / (1 + (r / b) ** q)
    return x / r * amp * cmath.exp(1j * phi)


xs = [0j, 0.01 + 0j, 0.1j, cmath.rect(0.17, -0.4), cmath.rect(0.3, 2.0), -0.58 + 0j,
      cmath.rect(2.0, 0.7), 1e300 + 0j]
cases = []
for cid, ps, why in (
    ("published", PUBLISHED,
     "by hand: Rapp g 4.65, A_sat 0.58, p 0.81; phase -345 degrees, b 0.17, q 4, in the formulas"),
    ("q1_positive", (1.0, 1.0, 2.0, 0.5, 0.25, 1.0),
     "by hand: q = 1, a positive phase scale, in the formulas"),
    ("q_fraction", (2.0, 1.5, 3.0, -1.2, 0.5, 2.5),
     "by hand: q = 2.5, below and above r = b, in the formulas"),
    ("no_phase", (4.65, 0.58, 0.81, 0.0, 0.17, 4.0),
     "by hand: a = 0 leaves Rapp's amplitude and no phase"),
):
    cases.append({"id": f"{OP}.{cid}", "op": OP, "args": {"samples": cx(xs), **dict(zip(NAMES, ps))},
                  "expected": cx([model(x, *ps) for x in xs]), "tol": TOL, "source": why})
cases.append({"id": f"{OP}.at_phase_saturation", "op": OP,
              "args": {"samples": cx([0.17 + 0j]), **dict(zip(NAMES, PUBLISHED))},
              "expected": cx([model(0.17 + 0j, *PUBLISHED)]), "tol": TOL,
              "source": "by hand: at r = b the phase is half its limit, -345 * 0.17^4/2 = -0.144074 degrees"})
for cid, r, ps, phi, why in (
    ("phase_through_r_power_overflow", 2.0**265, (4.65, 0.58, 0.81, 2.0**-1060, 2.0**1000, 4.0), 1.0,
     "by hand: r^q = 2^1060 and (b/r)^q = 2^2940 are past the doubles, but a r^q = 1, so the "
     "phase is 1/(1 + 2^-2940) = 1; the drive 2^265 puts Rapp's amplitude at A_sat"),
    ("phase_through_b_power_overflow", 2.0**1000, (4.65, 0.58, 0.81, -(2.0**-1064), 2.0**266, 4.0),
     -1.0, "by hand: b^q = 2^1064 and (r/b)^q = 2^2936 are past the doubles, but a b^q = -1, so the "
     "phase is -1/(1 + 2^-2936) = -1; Rapp's amplitude is A_sat"),
    ("no_phase_past_the_doubles", 1e250, (4.65, 0.58, 0.81, 0.0, 1e300, 40.0), 0.0,
     "by hand: r^q = 1e10000 and even r^(q/4) are past the doubles, but a = 0 makes no phase: "
     "Rapp's amplitude A_sat"),
):
    cases.append({"id": f"{OP}.{cid}", "op": OP, "args": {"samples": cx([r]), **dict(zip(NAMES, ps))},
                  "expected": cx([0.58 * cmath.exp(1j * phi)]), "tol": TOL, "source": why})
cases.append({"id": f"{OP}.empty", "op": OP, "args": {"samples": cx([]), **dict(zip(NAMES, PUBLISHED))},
              "expected": cx([]), "tol": TOL, "source": "by hand: no samples in, none out"})
for cid, change, why in (
    ("phase_scale_inf", {"phase_scale": "inf"}, "phase_scale must be finite"),
    ("phase_saturation_zero", {"phase_saturation": 0.0}, "phase_saturation must be positive"),
    ("phase_saturation_negative", {"phase_saturation": -0.17}, "phase_saturation must be positive"),
    ("phase_power_zero", {"phase_power": 0.0}, "phase_power must be positive"),
    ("phase_power_nan", {"phase_power": "nan"}, "phase_power must be finite"),
    ("gain_zero", {"gain": 0.0}, "Rapp's gain must be positive"),
    ("smoothness_negative", {"smoothness": -1.0}, "Rapp's smoothness must be positive"),
):
    cases.append({"id": f"{OP}.{cid}", "op": OP,
                  "args": {"samples": cx([0.1 + 0j]), **dict(zip(NAMES, PUBLISHED)), **change},
                  "error": "invalid_argument", "source": why})

doc = {
    "schema": 1,
    "suite": "modified_rapp",
    "description": "Rapp's amplifier with AM/PM (conventions: Channel, Amplifier models, Modified "
                   "Rapp; ADR 0795).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "modified_rapp.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/modified_rapp.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
