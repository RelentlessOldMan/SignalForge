"""Writes vectors/cases/step_response.json, stdlib only.

Step response (conventions: Step response; ADR 0714), in exact rational arithmetic. Levels are
placed in the samples' own units (y0 + L (yf - y0)) and crossings interpolated there, rather than
on the library's normalised s, so the two meet only at the definition.

Hand check: x = (0, 0, 1/2, 1, 5/4, 1, 1) at 1 Hz. The 10 % level 1/10 is reached on the segment
from 1 to 2 at 1 + (1/10)/(1/2) = 6/5, the 90 % level 9/10 on the segment from 2 to 3 at
2 + (2/5)/(1/2) = 14/5, so the rise time is 8/5. The last sample outside 1 +- 1/50 is 4 (5/4,
above), and the response falls to 51/50 at 4 + (51/50 - 5/4)/(1 - 5/4) = 4 + 23/25. Overshoot
1/4, undershoot 0, peak 5/4 at 4 s.

Run from the repo root: python vectors/generators/step_response.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import pathlib
import sys
from fractions import Fraction as Fr

TOL = {"abs": 1e-12, "rel": 1e-12}
NAN = "nan"


def step(x, fs, initial=None, final=None, band=0.02, low=0.1, high=0.9):
    x = [Fr(v) for v in x]
    fs = Fr(fs)
    y0 = x[0] if initial is None else Fr(initial)
    yf = x[-1] if final is None else Fr(final)
    a = yf - y0
    up = a > 0

    def past(v, level):  # v at or beyond level in the step's direction
        return v >= level if up else v <= level

    def when(frac):
        level = y0 + Fr(str(frac)) * a
        for k, v in enumerate(x):
            if past(v, level):
                if k == 0:
                    return Fr(0)
                return (k - 1 + (level - x[k - 1]) / (v - x[k - 1])) / fs
        return None

    t_lo, t_hi = when(low), when(high)
    rise = None if t_hi is None else t_hi - t_lo
    half = Fr(str(band)) * abs(a)  # the decimal value; the double is within 2^-53 of it
    out = [k for k, v in enumerate(x) if abs(v - yf) > half]
    if not out:
        settle = Fr(0)
    elif out[-1] == len(x) - 1:
        settle = None
    else:
        k = out[-1]
        # above the band in the step's direction or below it
        edge = yf + half if (x[k] > yf) else yf - half
        settle = (k + (edge - x[k]) / (x[k + 1] - x[k])) / fs
    frac = [(v - y0) / a for v in x]
    top = max(range(len(x)), key=lambda k: (frac[k], -k))
    return {"rise_time": rise, "settling_time": settle,
            "overshoot": max(Fr(0), frac[top] - 1), "undershoot": max(Fr(0), -min(frac)),
            "peak": x[top], "peak_time": top / fs}


hand = step([0, 0, 0.5, 1, 1.25, 1, 1], 1)
assert (hand["rise_time"], hand["settling_time"]) == (Fr(8, 5), Fr(123, 25)), hand
assert (hand["overshoot"], hand["peak"], hand["peak_time"]) == (Fr(1, 4), Fr(5, 4), 4)

cases = []


def num(v):
    return NAN if v is None else float(v)


def add(cid, x, fs, why, tol=TOL, **kw):
    names = {"initial": "initial", "final": "final", "band": "settling_band",
             "low": "rise_low", "high": "rise_high"}
    args = {"samples": [float(v) for v in x], "sample_rate": float(fs)}
    args.update({names[k]: float(v) for k, v in kw.items()})
    r = step(x, fs, **kw)
    cases.append({"id": f"step_response.{cid}", "op": "step_response", "args": args,
                  "expected": {k: num(v) for k, v in r.items()}, "tol": tol, "source": why})
    return r


add("hand", [0, 0, 0.5, 1, 1.25, 1, 1], 1, "hand derivation above")
add("falling", [2.0, 2.0, 1.5, 0.375, 0.5, 0.5], 4,
    "a falling step 2 -> 1/2 at 4 Hz with overshoot below the final value, exact")
ring = [0.0, 0.25, 0.75, 1.125, 1.25, 1.0625, 0.875, 0.9375, 1.03125, 1.015625, 0.9921875, 1.0]
add("ringing", ring, 8, "a ringing response at 8 Hz: first crossings for the rise, last exit "
    "from the band for settling, exact")
add("narrow_band", ring, 8, "the same with a 0.5 % band and 5-95 % rise levels, exact",
    band=0.005, low=0.05, high=0.95)
add("never_rises", [0.0, 0.125, 0.25, 0.375], 2, "final 1 never approached: rise time and "
    "settling NaN", final=1.0)
add("starts_past_low", [0.5, 0.75, 1.0, 1.0], 1, "initial 0 below the first sample: the 10 % "
    "level is reached at 0", initial=0.0)
add("level_at_start", [0.5, 0.5, 1.0, 1.0], 1, "the first two samples exactly on the 50 % low "
    "level: reached at 0, not on the flat segment after", initial=0.0, low=0.5)
add("inside_band", [0.99, 1.0, 1.01, 1.0], 1, "every sample within 2 % of the step: settling 0, "
    "rise 0", initial=0.0)
add("undershoot", [0.0, -0.25, 0.5, 1.0, 1.0], 2, "a dip below the initial value first: "
    "undershoot 1/4, exact")
add("peak_tie", [0.0, 1.5, 1.0, 1.5, 1.0], 1, "two equal peaks: the first, exact")
add("given_final", [0.0, 0.5, 1.0, 1.25, 1.125], 1, "final 1 given, the record ends outside the "
    "band: settling NaN", final=1.0)
add("two_samples", [0.0, 1.0], 1000, "two samples at 1 kHz: rise 0.8 ms, settled at the end")
big = 1.75 * 2.0**1023
add("huge_scale", [-big, -big, 0.0, big, big], 1, "from -1.75 2^1023 to 1.75 2^1023: x - y0 "
    "overflows, so it is halved, exact", tol={"abs": 1e-12, "rel": 1e-12})
add("sample_overflows", [-1.5 * 2.0**1023, 1.5 * 2.0**1023, 0.0, 0.0], 1, "the step from "
    "-1.5 2^1023 to 0 is a double, but the overshoot to 1.5 2^1023 overflows: halved, overshoot "
    "1, exact")
add("tiny_scale", [v * 2.0**-1000 for v in ring], 8, "the ringing case at 2^-1000: times and "
    "fractions as at 1, exact", tol={"abs": 1e-300, "rel": 1e-12})

add("span_overflows", [0.0, -1.5 * 2.0**1023, 2.0**1023, 1.0], 1, "fractions -1.5 2^1023 then "
    "2^1023 differ by more than the largest double: the band edge 1 - 2^1023 is crossed a fifth "
    "of the way along", band=2.0**1023)


def err(cid, why, **args):
    cases.append({"id": f"step_response.{cid}", "op": "step_response", "args": args,
                  "error": "invalid_argument", "source": why})


ok = [0.0, 0.5, 1.0]
err("one_sample", "fewer than two samples", samples=[1.0], sample_rate=1.0)
err("nan_sample", "a NaN sample", samples=[0.0, "nan", 1.0], sample_rate=1.0)
err("zero_rate", "sample_rate 0", samples=ok, sample_rate=0.0)
err("flat", "final equals initial", samples=[1.0, 2.0, 1.0], sample_rate=1.0)
err("given_flat", "the given final equals the first sample", samples=ok, sample_rate=1.0,
    final=0.0)
err("nan_initial", "initial NaN", samples=ok, sample_rate=1.0, initial="nan")
err("zero_band", "settling_band 0", samples=ok, sample_rate=1.0, settling_band=0.0)
err("low_zero", "rise_low 0", samples=ok, sample_rate=1.0, rise_low=0.0)
err("low_above_high", "rise_low above rise_high", samples=ok, sample_rate=1.0, rise_low=0.9,
    rise_high=0.1)
err("high_above_one", "rise_high above 1", samples=ok, sample_rate=1.0, rise_high=1.5)
err("too_far", "1e300 is 1e620 steps from 1e-320: the fraction is not a double",
    samples=[1e-320, 1e300, 2e-320], sample_rate=1.0)

check = "--check" in sys.argv[1:]
doc = {"schema": 1, "suite": "step_response",
       "description": "Step response (conventions: Step response; ADR 0714).",
       "cases": cases}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "step_response.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if check:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/step_response.py")
    print(f"{out} is up to date")
else:
    out.write_text(text, encoding="utf-8", newline="\n")
    print(f"wrote {out} ({len(cases)} cases)")
