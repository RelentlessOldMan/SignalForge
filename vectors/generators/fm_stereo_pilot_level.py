"""Writes vectors/cases/fm_stereo_pilot_level.json, stdlib only (ADR 0939).

The pilot level, a lock detector for fm_stereo_pilot_phase (conventions: Analog modulation):
y = 0 at the start, and for each sample z = (2 x) sin(phase), y <- y + s (z - y), and the
output is y. For a pilot a sin(theta) the mean of z is a cos(theta - phase), so a locked loop
reads the pilot's amplitude and an unlocked one about 0.

The cases evaluate that recursion here with math.sin; independently, a phase of 0 gives z = 0
and a phase of pi/2 (whose sine is exactly 1) gives the running sums by hand.
It does not import NumPy or SignalForge.

Run from the repo root: python vectors/generators/fm_stereo_pilot_level.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import math
import pathlib
import random
import sys

cases = []
TOL = {"abs": 1e-15, "rel": 1e-13}


def level(x, phase, s):
    y, out = 0.0, []
    for v, p in zip(x, phase, strict=True):
        z = (2.0 * v) * math.sin(p)
        y += s * (z - y)
        out.append(y)
    return out


def add(name, x, phase, s, want=None, source=None, tol=TOL):
    if want is None:
        want = level(x, phase, s)
        source = "the recursion evaluated in the stdlib generator"
    cases.append({"id": f"fm_stereo_pilot_level.{name}", "op": "fm_stereo_pilot_level",
                  "args": {"signal": x, "phase": phase, "smoothing": s},
                  "expected": want, "tol": tol, "source": source})  # fmt: skip


def bad(name, why, **kw):
    args = {"signal": [0.1, 0.2], "phase": [0.0, 1.0], "smoothing": 0.1, **kw}
    cases.append({"id": f"fm_stereo_pilot_level.{name}", "op": "fm_stereo_pilot_level",
                  "args": args, "error": "invalid_argument", "source": why})  # fmt: skip


H = math.pi / 2
add("halves", [0.5] * 5, [H] * 5, 0.5, [0.5, 0.75, 0.875, 0.9375, 0.96875],
    "by hand: sin(pi/2) is 1, so z = 1 and y = 1/2, 3/4, 7/8, 15/16, 31/32",
    {"abs": 0, "rel": 0})  # fmt: skip
add("one_step", [0.25, -0.375], [H, H], 1.0, [0.5, -0.75],
    "by hand: smoothing 1 from y = 0 gives z = 2 x = 0.5, then 0.5 + (-0.75 - 0.5) = -0.75, "
    "all exact in binary", {"abs": 0, "rel": 0})  # fmt: skip
add("zero_phase", [0.7, -0.2, 0.9], [0.0, 0.0, 0.0], 0.3, [0.0, 0.0, 0.0],
    "by hand: sin 0 = 0, so z = 0 and y stays 0", {"abs": 0, "rel": 0})  # fmt: skip
add("negative_sine", [0.5, 0.5], [-H, -H], 0.25, [-0.25, -0.4375],
    "by hand: z = -1; y = -1/4, then -1/4 + (-1 + 1/4)/4 = -7/16", {"abs": 0, "rel": 0})  # fmt: skip
add("empty", [], [], 0.5, [], "no samples in, none out")
for s, want in ((1.0, [1.6e308, -1.6e308]), (0.5, [0.8e308, -0.4e308]), (0.25, [4e307, -1e307])):
    add(f"opposite_extremes_{s}", [8e307, -8e307], [H, H], s, want,
        "by hand: z = 1.6e308 then -1.6e308, y = s z then y + s (z - y), between y and z though "
        "z - y is past the doubles (ADR 0946)", {"abs": 0, "rel": 1e-15})  # fmt: skip
M = sys.float_info.max
add("rounding_past_the_top", [-8.436536739252796e306, M / 2], [H, H], 1.0,
    [-1.6873073478505592e307, M],
    "by hand: smoothing 1 makes y = z = 2 x each sample, all exact; the halves round past the "
    "doubles there, so the level is held between y and z (ADR 0949)", {"abs": 0, "rel": 0})  # fmt: skip
A = 2.0**1022
add("back_to_zero", [1.5 * A, 1.5 * A, -1.125 * A], [H, H, H], 0.5, [1.5 * A, 2.25 * A, 0.0],
    "by hand at smoothing 1/2: y = 0.75 2^1023, 1.125 2^1023, then z = -1.125 2^1023 and "
    "z - y overflows; the new level is 0, exactly (ADR 0946)", {"abs": 0, "rel": 0})  # fmt: skip

rng = random.Random(939)
x = [rng.uniform(-1, 1) for _ in range(24)]
ph = [rng.uniform(-math.pi, math.pi) for _ in range(24)]
add("random", x, ph, 0.2)
add("slow", x, ph, 0.01)
fs, fp, a = 192e3, 19e3, 0.1
th = [2 * math.pi * fp / fs * n for n in range(40)]
add("locked_pilot", [a * math.sin(t) for t in th], th, 0.05)

bad("smoothing_zero", "smoothing must be in (0, 1]", smoothing=0.0)
bad("smoothing_over_one", "smoothing must be in (0, 1]", smoothing=1.5)
bad("smoothing_nan", "smoothing must be in (0, 1]", smoothing="nan")
bad("signal_nan", "signal must be finite", signal=[0.1, "nan"])
bad("phase_inf", "phase must be finite", phase=[0.0, "inf"])
bad("phase_short", "phase must be as long as signal", phase=[0.0])
bad("overflow", "2 x past the doubles", signal=[1e308], phase=[H])
bad("doubling_first", "2 x is past the doubles though 2 (x sin(pi/6)) is not: the order is "
    "2 x first (ADR 0939)", signal=[1e308], phase=[math.pi / 6])  # fmt: skip

doc = {
    "schema": 1,
    "suite": "fm_stereo_pilot_level",
    "description": "FM stereo pilot level, a lock detector (conventions: Analog modulation; "
    "ADR 0939).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "fm_stereo_pilot_level.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if out.read_text(encoding="utf-8") != text:
        sys.exit(f"{out} is out of date: run python vectors/generators/fm_stereo_pilot_level.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
