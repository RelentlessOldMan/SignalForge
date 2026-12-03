"""Writes vectors/cases/pulse_metrics.json, stdlib only.

Pulse metrics (conventions: Pulse metrics; ADR 0716), in exact rational arithmetic. Levels are
placed in the samples' own units (base + L (top - base)) and crossings interpolated there, rather
than on the library's normalised s, so the two meet only at the definition.

Hand check: x = (0, 0, 1, 2, 2, 1, 0, 0) at 1 Hz, base 0, top 2. Rising, the 10 %, 50 % and 90 %
levels 1/5, 1 and 9/5 are reached at 6/5, 2 and 14/5; the first sample at 9/5 or above is 3.
After it the samples fall below 9/5 at 4 + 1/5, below 1 at 5 (x[5] = 1 is not below 1, x[6] is)
and below 1/5 at 5 + 4/5. Rise 8/5, fall 8/5, width 3, edges 2 and 5.

Run from the repo root: python vectors/generators/pulse_metrics.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import pathlib
import sys
from fractions import Fraction as Fr

TOL = {"abs": 1e-12, "rel": 1e-12}
NAN = "nan"


def pulse(x, fs, base_level=None, top_level=None, low=0.1, mid=0.5, high=0.9):
    x = [Fr(v) for v in x]
    fs = Fr(fs)
    b = x[0] if base_level is None else Fr(base_level)
    top = top_level
    if top is None:
        hi, lo = max(x), min(x)
        top = hi if hi - b >= b - lo else lo
    a = Fr(top) - b
    up = a > 0

    def at_or_past(v, level):
        return v >= level if up else v <= level

    def level(frac):
        return b + Fr(str(frac)) * a

    def rise_to(frac):
        y = level(frac)
        for k, v in enumerate(x):
            if at_or_past(v, y):
                return Fr(0) if k == 0 else (k - 1 + (y - x[k - 1]) / (v - x[k - 1])) / fs
        return None

    k_top = next((k for k, v in enumerate(x) if at_or_past(v, level(high))), len(x))

    def fall_below(frac):
        y = level(frac)
        for k in range(k_top + 1, len(x)):
            if not at_or_past(x[k], y):
                return (k - 1 + (x[k - 1] - y) / (x[k - 1] - x[k])) / fs
        return None

    def minus(p, q):
        return None if p is None or q is None else p - q

    lead = {f: rise_to(f) for f in (low, mid, high)}
    trail = {f: fall_below(f) for f in (low, mid, high)}
    return {"rise_time": minus(lead[high], lead[low]), "fall_time": minus(trail[low], trail[high]),
            "width": minus(trail[mid], lead[mid]), "leading_edge": lead[mid],
            "trailing_edge": trail[mid]}


hand = pulse([0, 0, 1, 2, 2, 1, 0, 0], 1)
assert hand == {"rise_time": Fr(8, 5), "fall_time": Fr(8, 5), "width": 3, "leading_edge": 2,
                "trailing_edge": 5}, hand

cases = []


def num(v):
    return NAN if v is None else float(v)


def add(cid, x, fs, why, tol=TOL, **kw):
    args = {"samples": [float(v) for v in x], "sample_rate": float(fs)}
    args.update({k: float(v) for k, v in kw.items()})
    r = pulse(x, fs, **kw)
    cases.append({"id": f"pulse_metrics.{cid}", "op": "pulse_metrics", "args": args,
                  "expected": {k: num(v) for k, v in r.items()}, "tol": tol, "source": why})
    return r


add("hand", [0, 0, 1, 2, 2, 1, 0, 0], 1, "hand derivation above")
add("negative", [3.0, 3.0, 1.5, -0.5, -0.25, 0.5, 2.75, 3.0], 8,
    "a negative pulse from 3 to the farthest sample -1/2 at 8 Hz, exact")
ring = [0.0, 0.125, 0.75, 1.25, 0.875, 1.0625, 0.9375, 1.0, 0.5, 0.0625, -0.125, 0.0]
add("ringing", ring, 4, "overshoot and ringing on top, given top 1: the dip to 7/8 below 9/10 "
    "starts the trailing edge's high crossing, exact", top_level=1.0)
add("default_top_overshoot", ring, 4, "the same with the default top, the 5/4 overshoot, exact")
add("custom_levels", ring, 4, "20-50-80 % levels, given base and top, exact", base_level=0.0,
    top_level=1.0, low=0.2, high=0.8)
add("high_one", [0.0, 0.5, 1.0, 1.0, 0.25, 0.0], 2, "high level 1, reached only at the top "
    "samples: falling below it is the first sample under 1, exact", high=1.0)
add("runt", [0.0, 0.25, 0.625, 0.5, 0.0], 1, "never reaches 9/10 of the given top 1: rise, fall, "
    "width and trailing edge NaN; the leading edge is measured", top_level=1.0)
add("never_ends", [0.0, 1.0, 1.0, 0.75], 1, "falls below 9/10 but not 1/2 before the record "
    "ends: fall, width and trailing edge NaN")
add("starts_at_top", [1.0, 1.0, 0.0, 0.0], 1, "the first sample is the top: leading edge and rise "
    "0", base_level=0.0)
add("on_the_level", [0.0, 0.5, 0.5, 1.0, 0.5, 0.5, 0.0], 1, "samples exactly on the mid level: "
    "reached at 1, fallen below only at 6, exact")
add("tie_goes_up", [0.0, 2.0, 0.0, -2.0, 0.0], 1, "max and min equally far from base: top is the "
    "max")
add("two_samples", [0.0, 1.0], 1000, "two samples: only a leading edge")
big = 1.5 * 2.0**1023
add("huge_scale", [-big, -big, big, big, -big], 1, "from -1.5 2^1023 to 1.5 2^1023: x - base "
    "overflows, so it is halved, exact")
add("tiny_scale", [v * 2.0**-1000 for v in ring], 4, "the ringing case at 2^-1000, exact",
    tol={"abs": 1e-300, "rel": 1e-12}, top_level=2.0**-1000)

add("span_overflows", [0.0, 1.0, 2.0**1023, -(2.0**1023)], 1, "fractions 2^1023 then -2^1023 "
    "differ by more than the largest double: every level is crossed half way along",
    top_level=1.0)

def err(cid, why, **args):
    cases.append({"id": f"pulse_metrics.{cid}", "op": "pulse_metrics", "args": args,
                  "error": "invalid_argument", "source": why})


ok = [0.0, 1.0, 0.0]
err("one_sample", "fewer than two samples", samples=[1.0], sample_rate=1.0)
err("nan_sample", "a NaN sample", samples=[0.0, "nan", 0.0], sample_rate=1.0)
err("zero_rate", "sample_rate 0", samples=ok, sample_rate=0.0)
err("flat", "every sample equal: top equals base", samples=[1.0, 1.0, 1.0], sample_rate=1.0)
err("given_flat", "the given top equals the first sample", samples=ok, sample_rate=1.0,
    top_level=0.0)
err("nan_base", "base NaN", samples=ok, sample_rate=1.0, base_level="nan")
err("low_zero", "low 0", samples=ok, sample_rate=1.0, low=0.0)
err("low_above_mid", "low above mid", samples=ok, sample_rate=1.0, low=0.6)
err("mid_above_high", "mid above high", samples=ok, sample_rate=1.0, mid=0.95)
err("high_above_one", "high above 1", samples=ok, sample_rate=1.0, high=1.5)
err("too_far", "1e300 is 1e620 steps from 1e-320: the fraction is not a double",
    samples=[1e-320, 1e300, 1e-320], sample_rate=1.0, top_level=2e-320)

check = "--check" in sys.argv[1:]
doc = {"schema": 1, "suite": "pulse_metrics",
       "description": "Pulse metrics (conventions: Pulse metrics; ADR 0716).",
       "cases": cases}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "pulse_metrics.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if check:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/pulse_metrics.py")
    print(f"{out} is up to date")
else:
    out.write_text(text, encoding="utf-8", newline="\n")
    print(f"wrote {out} ({len(cases)} cases)")
