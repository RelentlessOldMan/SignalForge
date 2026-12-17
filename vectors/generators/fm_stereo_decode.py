"""Writes vectors/cases/fm_stereo_decode.json, stdlib only (ADR 0936).

FM stereo decoding (conventions: Analog modulation, fm_stereo_decode): with the composite's
pilot phase theta = 2 pi (k - round(k)), k = n nu, nu = fmod(pilot_frequency, sample_rate)/
sample_rate, the mid is m = h * c and the half side d = h * (c sin 2 theta), h the causal FIR
taps, and

    left = (m + 2 d)/(1 - p),  right = (m - 2 d)/(1 - p).

The generator evaluates that term by term. Independently, for the pilot at an eighth of the
sample rate and the eight-tap moving average, every sine of theta, 2 theta and 3 theta sums to
0 over the window and sin^2 2 theta to 4, so once the window is full constant channels come
back exactly: the generator builds such a composite by the ADR 0928 formula and checks it.
It does not import NumPy or SignalForge.

Run from the repo root: python vectors/generators/fm_stereo_decode.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write (numbers
within 1e-13, since C math libraries can differ in the last bit).
"""

import json
import math
import pathlib
import sys

cases = []
SRC = "the conventions formula, evaluated term by term (this generator)"
TOL = {"abs": 1e-14, "rel": 1e-12}


def thetas(n, fp, fs):
    nu = math.fmod(fp, fs) / fs
    out = []
    for i in range(n):
        k = i * nu
        out.append(2 * math.pi * (k - round(k)))
    return out


def composite(left, right, fp, fs, p):
    out = []
    for lt, rt, th in zip(left, right, thetas(len(left), fp, fs), strict=True):
        mid, side = 0.5 * lt + 0.5 * rt, 0.5 * lt - 0.5 * rt
        out.append((1 - p) * (mid + side * math.sin(2 * th)) + p * math.sin(th))
    return out


def fir(h, x):
    return [sum(h[j] * x[i - j] for j in range(len(h)) if i - j >= 0) for i in range(len(x))]


def decode(c, fp, fs, p, h):
    m = fir(h, c)
    d = fir(h, [v * math.sin(2 * th) for v, th in zip(c, thetas(len(c), fp, fs), strict=True)])
    return ([(a + 2 * b) / (1 - p) for a, b in zip(m, d, strict=True)],
            [(a - 2 * b) / (1 - p) for a, b in zip(m, d, strict=True)])  # fmt: skip


def add(name, c, fp, fs, p, h, source=SRC):
    left, right = decode(c, fp, fs, p, h)
    cases.append({"id": f"fm_stereo_decode.{name}", "op": "fm_stereo_decode",
                  "args": {"composite": c, "pilot_frequency": fp, "sample_rate": fs,
                           "pilot_level": p, "taps": h},
                  "expected": {"left": left, "right": right}, "tol": TOL, "source": source})  # fmt: skip
    return left, right


def bad(name, why, **kw):
    args = {"composite": [0.1, 0.2, -0.3], "pilot_frequency": 19000.0, "sample_rate": 152000.0,
            "pilot_level": 0.1, "taps": [0.5, 0.5], **kw}  # fmt: skip
    cases.append({"id": f"fm_stereo_decode.{name}", "op": "fm_stereo_decode", "args": args,
                  "error": "invalid_argument", "source": why})  # fmt: skip


# constant channels through the eight-tap moving average, the pilot at fs/8
AVG = [0.125] * 8
for name, fp, fs in (("constant_channels", 19000.0, 152000.0),
                     ("pilot_past_the_rate", 152000.0 + 19000.0, 152000.0)):  # fmt: skip
    c = composite([0.7] * 24, [-0.2] * 24, fp, fs, 0.1)
    left, right = add(name, c, fp, fs, 0.1, AVG,
                      SRC + "; from sample 7 on, left 0.7 and right -0.2 exactly, as the "
                      "moving average over whole pilot cycles leaves")  # fmt: skip
    assert all(abs(v - 0.7) < 1e-15 for v in left[7:]), left
    assert all(abs(v + 0.2) < 1e-15 for v in right[7:]), right

n = 40
lt = [0.8 * math.sin(2 * math.pi * 0.01 * i) for i in range(n)]
rt = [0.5 * math.cos(2 * math.pi * 0.013 * i + 0.4) for i in range(n)]
add("broadcast", composite(lt, rt, 19000.0, 192000.0, 0.09), 19000.0, 192000.0, 0.09,
    [0.02, 0.07, 0.16, 0.25, 0.25, 0.16, 0.07, 0.02])  # fmt: skip
# 19000/192000 is no binary fraction, so fp/fs at 2^30 rates up would lose its last digits;
# fmod(fp, fs) is exactly 19000
add("pilot_2_to_30_rates_up", composite(lt, rt, 19000.0, 192000.0, 0.09),
    192000.0 * 2**30 + 19000.0, 192000.0, 0.09, [0.25, 0.5, 0.25])  # fmt: skip
add("one_tap", [0.3, -0.1, 0.45, 0.2, -0.6], 1.0, 8.0, 0.0, [1.0])
add("two_taps", [0.3, -0.1, 0.45, 0.2, -0.6, 0.05], 1.0, 6.0, 0.25, [0.5, 0.5])
add("no_pilot_level", [1.0, 0.5, -0.5, 0.25], 3.0, 10.0, 0.0, [0.25, 0.5, 0.25])
add("empty", [], 19000.0, 152000.0, 0.1, [0.5, 0.5], "no samples in, none out")

bad("nan_sample", "composite must be finite", composite=[0.1, "nan"])
bad("infinite_sample", "composite must be finite", composite=[0.1, "inf"])
bad("pilot_level_one", "pilot_level must be in [0, 1)", pilot_level=1.0)
bad("negative_pilot_level", "pilot_level must be in [0, 1)", pilot_level=-0.1)
bad("zero_sample_rate", "sample_rate must be positive", sample_rate=0.0)
bad("zero_pilot", "pilot_frequency must be positive", pilot_frequency=0.0)
bad("no_taps", "taps must not be empty", taps=[])
bad("nan_tap", "taps must be finite", taps=[0.5, "nan"])
bad("overflow", "left = 1e308/(1 - 0.5) is past the doubles", composite=[1e308], pilot_level=0.5,
    taps=[1.0])  # fmt: skip
bad("left_overflow", "at n = 1, sin 2 theta = 1 and left = 1.8e308 is past (right is -6e307) the doubles",
    composite=[0.0, 6e307], pilot_level=0.0, taps=[1.0])  # fmt: skip
bad("right_overflow", "at n = 3, sin 2 theta = -1 and right = 1.8e308 is past (left is -6e307) the doubles",
    composite=[0.0, 0.0, 0.0, 6e307], pilot_level=0.0, taps=[1.0])  # fmt: skip

doc = {
    "schema": 1,
    "suite": "fm_stereo_decode",
    "description": "FM stereo decoding with the composite's pilot phase and FIR low-pass taps "
    "(conventions: Analog modulation; ADR 0936).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "fm_stereo_decode.json"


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
        sys.exit(f"{out} is out of date: run python vectors/generators/fm_stereo_decode.py")
    print(f"{out} is up to date")
    sys.exit(0)
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
out.write_text(head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n", encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
