"""Writes vectors/cases/fm_stereo_pilot.json, stdlib only (ADR 0937).

FM stereo pilot recovery and demultiplexing (conventions: Analog modulation):

- fm_stereo_pilot_phase(signal, pilot_frequency, sample_rate, kp, ki): with
  w0 = 2 pi fmod(pilot_frequency, sample_rate)/sample_rate and phi = v = 0 at the start, for
  each sample the output is phi, then e = x cos phi, v <- v + ki e,
  phi <- phi + w0 + kp e + v and phi <- phi - tau round(phi/tau).
- fm_stereo_demultiplex(composite, phase, pilot_level, taps): m = h * c,
  d = h * (c sin 2 phase), left = (m + 2d)/(1 - p), right = (m - 2d)/(1 - p).

The generator evaluates both term by term. Independently: with no gains, or no signal, the
phase is the nominal 2 pi (k - round(k)), k = n nu (to rounding, asserted); with the pilot at
an eighth of the rate and gains 1/2 and 1/4 the first three phases are worked by hand; and the
demultiplexer with the composite's own phase and the eight-tap moving average gives constant
channels back exactly.
It does not import NumPy or SignalForge.

Run from the repo root: python vectors/generators/fm_stereo_pilot.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write (numbers
within 1e-13, since C math libraries can differ in the last bit).
"""

import json
import math
import pathlib
import sys

cases = []
SRC = "the conventions formula, evaluated term by term (this generator)"
TOL = {"abs": 1e-13, "rel": 1e-12}


def nominal(n, fp, fs):
    nu = math.fmod(fp, fs) / fs
    return [2 * math.pi * (i * nu - round(i * nu)) for i in range(n)]


def pilot_phase(x, fp, fs, kp, ki):
    w0 = 2.0 * math.pi * (math.fmod(fp, fs) / fs)
    phi = v = 0.0
    out = []
    for s in x:
        out.append(phi)
        e = s * math.cos(phi)
        v += ki * e
        phi += w0 + kp * e + v
        phi -= math.tau * round(phi / math.tau)
    return out


def fir(h, x):
    return [sum(h[j] * x[i - j] for j in range(len(h)) if i - j >= 0) for i in range(len(x))]


def demux(c, phase, p, h):
    m = fir(h, c)
    d = fir(h, [v * math.sin(2 * t) for v, t in zip(c, phase, strict=True)])
    return ([(a + 2 * b) / (1 - p) for a, b in zip(m, d, strict=True)],
            [(a - 2 * b) / (1 - p) for a, b in zip(m, d, strict=True)])  # fmt: skip


def composite(left, right, fp, fs, p):
    out = []
    for lt, rt, th in zip(left, right, nominal(len(left), fp, fs), strict=True):
        mid, side = 0.5 * lt + 0.5 * rt, 0.5 * lt - 0.5 * rt
        out.append((1 - p) * (mid + side * math.sin(2 * th)) + p * math.sin(th))
    return out


def add_phase(name, x, fp, fs, kp, ki, source=SRC):
    out = pilot_phase(x, fp, fs, kp, ki)
    cases.append({"id": f"fm_stereo_pilot.{name}", "op": "fm_stereo_pilot_phase",
                  "args": {"signal": x, "pilot_frequency": fp, "sample_rate": fs, "kp": kp,
                           "ki": ki},
                  "expected": out, "tol": TOL, "source": source})  # fmt: skip
    return out


def add_demux(name, c, phase, p, h, source=SRC):
    left, right = demux(c, phase, p, h)
    cases.append({"id": f"fm_stereo_pilot.{name}", "op": "fm_stereo_demultiplex",
                  "args": {"composite": c, "phase": phase, "pilot_level": p, "taps": h},
                  "expected": {"left": left, "right": right}, "tol": TOL, "source": source})  # fmt: skip
    return left, right


def bad(name, op, why, **kw):
    if op == "fm_stereo_pilot_phase":
        args = {"signal": [0.1, 0.2, -0.3], "pilot_frequency": 19000.0, "sample_rate": 152000.0,
                "kp": 0.01, "ki": 1e-5, **kw}  # fmt: skip
    else:
        args = {"composite": [0.1, 0.2, -0.3], "phase": [0.0, 0.5, 1.0], "pilot_level": 0.1,
                "taps": [0.5, 0.5], **kw}  # fmt: skip
    cases.append({"id": f"fm_stereo_pilot.{name}", "op": op, "args": args,
                  "error": "invalid_argument", "source": why})  # fmt: skip


# no gains, or no signal: the nominal phase
X10 = [0.3, -0.8, 0.5, 0.9, -0.1, 0.2, 0.7, -0.6, 0.4, 0.0]
for name, x, kp, ki in (("no_gains", X10, 0.0, 0.0), ("no_signal", [0.0] * 10, 0.5, 0.25)):
    out = add_phase(name, x, 19000.0, 192000.0, kp, ki,
                    SRC + "; equal to the nominal 2 pi (k - round(k)) to rounding")  # fmt: skip
    assert all(abs(a - b) < 1e-14 for a, b in zip(out, nominal(10, 19000.0, 192000.0), strict=True))

# by hand: the pilot at fs/8 (w0 = pi/4), kp = 1/2, ki = 1/4, the signal all ones
#   n = 0: phi = 0; e = 1, v = 1/4, phi = pi/4 + 1/2 + 1/4 = pi/4 + 3/4
#   n = 1: e = cos(pi/4 + 3/4), v = 1/4 + e/4, phi = pi/4 + 3/4 + pi/4 + e/2 + v
ph = add_phase("worked", [1.0, 1.0, 1.0, 1.0], 19000.0, 152000.0, 0.5, 0.25,
               SRC + "; the first three phases worked by hand")  # fmt: skip
e1 = math.cos(math.pi / 4 + 0.75)
assert ph[0] == 0.0 and abs(ph[1] - (math.pi / 4 + 0.75)) < 1e-15, ph
assert abs(ph[2] - (math.pi / 2 + 1.0 + 0.75 * e1)) < 1e-15, ph

add_phase("wraps", [1.0] * 12, 19000.0, 152000.0, 2.0, 0.5,
          SRC + "; the phase wrapped into [-pi, pi] at every step")  # fmt: skip
add_phase("pilot_past_the_rate", X10[:6], 152000.0 + 19000.0, 152000.0, 0.1, 0.01)
FS, FP = 192000.0, 19000.0
x = [0.1 * math.sin(2 * math.pi * (FP + 20) / FS * i + 0.5)
     + 0.4 * math.sin(2 * math.pi * 0.01 * i) for i in range(60)]  # fmt: skip
add_phase("broadcast", x, FP, FS, 0.01, 2e-5)
# 19000/192000 is no binary fraction, so fp/fs at 2^30 rates up would lose its last digits;
# fmod(fp, fs) is exactly 19000
add_phase("pilot_2_to_30_rates_up", x[:20], FS * 2**30 + FP, FS, 0.01, 2e-5)
add_phase("empty", [], FP, FS, 0.01, 2e-5, "no samples in, none out")

# demultiplexing with the composite's own phase and the eight-tap moving average
c = composite([0.7] * 24, [-0.2] * 24, 19000.0, 152000.0, 0.1)
left, right = add_demux("constant_channels", c, nominal(24, 19000.0, 152000.0), 0.1, [0.125] * 8,
                        SRC + "; from sample 7 on, left 0.7 and right -0.2 exactly")  # fmt: skip
assert all(abs(v - 0.7) < 1e-15 for v in left[7:]) and all(abs(v + 0.2) < 1e-15 for v in right[7:])
add_demux("any_phase", [0.3, -0.1, 0.45, 0.2, -0.6, 0.05], [0.0, 0.4, -1.2, 3.0, -3.1, 2.2], 0.25,
          [0.5, 0.5])  # fmt: skip
add_demux("one_tap", [1.0, 0.5, -0.5, 0.25], [0.1, 0.2, 0.3, 0.4], 0.0, [1.0])
add_demux("empty_composite", [], [], 0.1, [0.5, 0.5], "no samples in, none out")

P = "fm_stereo_pilot_phase"
bad("nan_signal", P, "signal must be finite", signal=[0.1, "nan"])
bad("infinite_signal", P, "signal must be finite", signal=["inf"])
bad("negative_kp", P, "kp must not be negative", kp=-0.01)
bad("nan_ki", P, "ki must be finite", ki="nan")
bad("negative_ki", P, "ki must not be negative", ki=-1e-5)
bad("zero_sample_rate", P, "sample_rate must be positive", sample_rate=0.0)
bad("zero_pilot", P, "pilot_frequency must be positive", pilot_frequency=0.0)
bad("kp_overflow", P, "kp e = 2e308 is past the doubles", signal=[1e308], kp=2.0, ki=0.0)
bad("ki_overflow", P, "v = ki e = 2e308 is past the doubles", signal=[1e308], kp=0.0, ki=2.0)
D = "fm_stereo_demultiplex"
bad("nan_composite", D, "composite must be finite", composite=[0.1, "nan", 0.2])
bad("nan_phase", D, "phase must be finite", phase=[0.0, "nan", 1.0])
bad("phase_too_short", D, "phase must be as long as composite", phase=[0.0, 0.5])
bad("pilot_level_one", D, "pilot_level must be in [0, 1)", pilot_level=1.0)
bad("negative_pilot_level", D, "pilot_level must be in [0, 1)", pilot_level=-0.1)
bad("no_taps", D, "taps must not be empty", taps=[])
bad("nan_tap", D, "taps must be finite", taps=[0.5, "nan"])
bad("left_overflow", D, "sin 2 phase = 1 and left = 1.8e308 is past the doubles",
    composite=[6e307], phase=[math.pi / 4], pilot_level=0.0, taps=[1.0])  # fmt: skip
bad("right_overflow", D, "sin 2 phase = -1 and right = 1.8e308 is past the doubles",
    composite=[6e307], phase=[-math.pi / 4], pilot_level=0.0, taps=[1.0])  # fmt: skip

doc = {
    "schema": 1,
    "suite": "fm_stereo_pilot",
    "description": "FM stereo pilot recovery by a phase-locked loop and demultiplexing with a "
    "given pilot phase (conventions: Analog modulation; ADR 0937).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "fm_stereo_pilot.json"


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
        sys.exit(f"{out} is out of date: run python vectors/generators/fm_stereo_pilot.py")
    print(f"{out} is up to date")
    sys.exit(0)
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
out.write_text(head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n", encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
