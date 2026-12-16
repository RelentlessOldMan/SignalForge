"""Writes vectors/cases/fm_stereo_composite.json, stdlib only (ADR 0928).

The FM stereo multiplex (conventions: Analog modulation): with nu = fmod(pilot_frequency,
sample_rate)/sample_rate, u = nu*n - round(nu*n) and theta = 2 pi u,

    y[n] = (1 - p) (M[n] + S[n] sin(2 theta)) + p sin(theta),
    M = 0.5 L + 0.5 R,  S = 0.5 L - 0.5 R,

the sum channel at baseband, the difference on a suppressed subcarrier at twice the pilot, and
the pilot at level p. It does not import NumPy or SignalForge.

- With the pilot at an eighth of the sample rate, theta = n pi/4 and the sines are 0, sqrt(1/2),
  1, ...: those cases are by hand.
- The rest evaluate the formula.

Run from the repo root: python vectors/generators/fm_stereo_composite.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write (numbers
within 1e-13, since C math libraries can differ in the last bit).
"""

import json
import math
import pathlib
import sys

cases = []
SRC = "the conventions formula, evaluated sample by sample (this generator)"
TOL = {"abs": 1e-12, "rel": 1e-12}


def composite(left, right, fp, fs, p):
    nu = math.fmod(fp, fs) / fs
    out = []
    for n, (lv, rv) in enumerate(zip(left, right, strict=True)):
        k = n * nu
        theta = 2.0 * math.pi * (k - round(k))
        m, s = 0.5 * lv + 0.5 * rv, 0.5 * lv - 0.5 * rv
        out.append((1.0 - p) * (m + s * math.sin(2.0 * theta)) + p * math.sin(theta))
    return out


def add(name, left, right, fp, fs, p, expected=None, source=SRC, tol=TOL):
    got = composite(left, right, fp, fs, p)
    if expected is not None:
        for e, g in zip(expected, got, strict=True):
            assert abs(e - g) <= 1e-14 * max(1.0, abs(e)), (name, e, g)
    cases.append({"id": f"fm_stereo_composite.{name}", "op": "fm_stereo_composite",
                  "args": {"left": left, "right": right, "pilot_frequency": fp,
                           "sample_rate": fs, "pilot_level": p},
                  "expected": got if expected is None else expected,
                  "tol": tol, "source": source})  # fmt: skip


# pilot at fs/8: sin(theta) = sin(n pi/4), sin(2 theta) = sin(n pi/2)
H = math.sqrt(0.5)
S1 = [0.0, H, 1.0, H, 0.0, -H, -1.0, -H]
S2 = [0.0, 1.0, 0.0, -1.0] * 2
add("pilot_only_by_hand", [0.0] * 8, [0.0] * 8, 6000.0, 48000.0, 0.1,
    expected=[0.1 * v for v in S1],
    source="by hand: silence leaves 0.1 sin(n pi/4)")  # fmt: skip
add("mono_by_hand", [0.5] * 8, [0.5] * 8, 6000.0, 48000.0, 0.1,
    expected=[0.45 + 0.1 * v for v in S1],
    source="by hand: L = R = 0.5 gives 0.9*0.5 + 0.1 sin(n pi/4)")  # fmt: skip
add("left_only_by_hand", [1.0] * 8, [0.0] * 8, 6000.0, 48000.0, 0.0,
    expected=[0.5 + 0.5 * v for v in S2],
    source="by hand: L = 1, R = 0, no pilot gives 0.5 + 0.5 sin(n pi/2)")  # fmt: skip
add("right_only_by_hand", [0.0] * 8, [1.0] * 8, 6000.0, 48000.0, 0.0,
    expected=[0.5 - 0.5 * v for v in S2],
    source="by hand: L = 0, R = 1, no pilot gives 0.5 - 0.5 sin(n pi/2)")  # fmt: skip
add("pilot_past_the_rate_by_hand", [0.0] * 8, [0.0] * 8, 54000.0, 48000.0, 0.5,
    expected=[0.5 * v for v in S1],
    source="by hand: 54 kHz at 48 kHz is 6 kHz, so 0.5 sin(n pi/4)")  # fmt: skip
add("huge_pilot_frequency_by_hand", [0.0] * 3, [0.0] * 3, 2.0**1000, 0.375, 0.5,
    expected=[0.0, -math.sqrt(3) / 4, math.sqrt(3) / 4],
    source="by hand: 2^1000 mod 3/8 = 2^-3 (2^1003 mod 3) = 1/4, so nu = 2/3 and "
    "theta = 0, -2 pi/3, 2 pi/3")  # fmt: skip
add("empty_by_hand", [], [], 19000.0, 48000.0, 0.1, expected=[],
    source="by hand: no samples in, none out")  # fmt: skip

L = [math.sin(2 * math.pi * 1000 * n / 192000) for n in range(48)]
R = [0.7 * math.cos(2 * math.pi * 3100 * n / 192000 + 0.4) for n in range(48)]
add("broadcast_192k", L, R, 19000.0, 192000.0, 0.09)
add("broadcast_228k", L, R, 19000.0, 228000.0, 0.1)
add("no_pilot", L, R, 19000.0, 192000.0, 0.0)
add("long_record", [0.25] * 40, [-0.25] * 40, 19000.0, 44100.0, 0.08)
add("large_values", [1e308] * 4, [1e308] * 4, 6000.0, 48000.0, 0.0, expected=[1e308] * 4,
    source="by hand: L = R = 1e308 gives 1e308, the halves taken first so nothing overflows",
    tol={"abs": 0, "rel": 0})  # fmt: skip

base = {"left": [0.1, 0.2], "right": [0.3, -0.1], "pilot_frequency": 19000.0,
        "sample_rate": 48000.0, "pilot_level": 0.1}  # fmt: skip
for name, args, why in (
    ("lengths_differ", {"right": [0.3]}, "left and right must be the same length"),
    ("nan_left", {"left": [0.1, "nan"]}, "left must be finite"),
    ("infinite_right", {"right": ["inf", 0.0]}, "right must be finite"),
    ("zero_pilot_frequency", {"pilot_frequency": 0.0}, "pilot_frequency must be positive"),
    ("negative_pilot_frequency", {"pilot_frequency": -19000.0},
     "pilot_frequency must be positive"),
    ("infinite_sample_rate", {"sample_rate": "inf"}, "sample_rate must be finite"),
    ("zero_sample_rate", {"sample_rate": 0.0}, "sample_rate must be positive"),
    ("pilot_level_one", {"pilot_level": 1.0}, "pilot_level must be in [0, 1)"),
    ("negative_pilot_level", {"pilot_level": -0.1}, "pilot_level must be in [0, 1)"),
    ("nan_pilot_level", {"pilot_level": "nan"}, "pilot_level must be finite"),
):  # fmt: skip
    cases.append({"id": f"fm_stereo_composite.{name}", "op": "fm_stereo_composite",
                  "args": base | args, "error": "invalid_argument", "source": why})  # fmt: skip

doc = {
    "schema": 1,
    "suite": "fm_stereo_composite",
    "description": "The FM stereo multiplex (conventions: Analog modulation; ADR 0928).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "fm_stereo_composite.json"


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
        sys.exit(f"{out} is out of date: run python vectors/generators/fm_stereo_composite.py")
    print(f"{out} is up to date")
    sys.exit(0)
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
out.write_text(head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n", encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
