"""Writes vectors/cases/pulse_train_metrics.json, stdlib only.

Pulse train metrics (conventions: Pulse train metrics; ADRs 0718, 0722), in exact rational
arithmetic.
As for pulse metrics, the levels are placed in the samples' own units (base + L (top - base)) and
the mid crossings interpolated there, not on the library's normalised s. Default levels are the
exact state levels (ADR 0717) rounded to doubles, as the library has them. The script refuses a
sample within 1e-9 of a reference level, or of a bin edge when the levels default, where the
library's rounding could decide a comparison the other way; a sample exactly on a level is kept
only if its fraction of the pulse is exact in doubles.

Hand check: x = (0, 0, 1, 1, 0, 0, 1, 1, 0, 0) at 1 Hz, base 0, top 1. The samples cross 1/2
upwards at 1.5 and 5.5, each reaching 9/10 at the next sample, and downwards at 3.5 and 7.5, each
falling below 1/10 at the next. Period (5.5 - 1.5)/1 = 4, width ((3.5 - 1.5) + (7.5 - 5.5))/2 = 2,
duty cycle 1/2. Each edge crosses 1/10 and 9/10 a tenth of a sample from its ends, so each rise
and fall time is 4/5 (exactly 0.9 - 0.1 as the doubles the levels are).

Run from the repo root: python vectors/generators/pulse_train_metrics.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import math
import pathlib
import sys
from fractions import Fraction as Fr

TOL = {"abs": 1e-12, "rel": 1e-12}
NAN = "nan"
NEAR = Fr(1, 10**9)


def state_levels(x, bins=100):
    a, b = min(x), max(x)
    counts = [0] * bins
    for v in x:
        u = (v - a) / (b - a) * bins
        if v not in (a, b):
            assert abs(u - round(u)) > NEAR, f"{float(v)} is on a bin edge"
        counts[min(math.floor(u), bins - 1)] += 1
    k_low = max(range(bins // 2), key=lambda j: (counts[j], -j))
    k_high = max(range((bins + 1) // 2, bins), key=lambda j: (counts[j], j))
    return [Fr(float(a + Fr(2 * k + 1, 2 * bins) * (b - a))) for k in (k_low, k_high)]


def double_fraction(v, b, top):
    """The library's rounded fraction of the pulse (conventions: Step response)."""
    v, b, top = float(v), float(b), float(top)
    step, d = top - b, v - b
    if math.isinf(step) or math.isinf(d):
        step, d = top / 2 - b / 2, v / 2 - b / 2
    return Fr(d / step)


def train(x, fs, base_level=None, top_level=None, low=0.1, mid=0.5, high=0.9):
    x = [Fr(v) for v in x]
    fs = Fr(fs)
    if base_level is None or top_level is None:
        lo_state, hi_state = state_levels(x)
    b = lo_state if base_level is None else Fr(base_level)
    top = hi_state if top_level is None else Fr(top_level)
    a = top - b
    for v in x:
        f = (v - b) / a
        for frac in (low, mid, high):
            if f == Fr(frac):
                assert double_fraction(v, b, top) == f, f"{float(v)} is on a level, rounded"
            else:
                assert abs(f - Fr(frac)) > NEAR, f"{float(v)} is near a level"

    def past(v, frac):
        return (v - b) / a >= Fr(frac)

    def at(k, frac):
        y = b + Fr(frac) * a
        return k - 1 + (y - x[k - 1]) / (x[k] - x[k - 1])

    def cross_at(k):
        return at(k, mid) / fs

    def lasted(k, frac, start):
        return None if start is None else (at(k, frac) - start) / fs

    rising, falling, rises, falls = [], [], [], []
    up = start_high = past(x[0], mid)
    cross = start = None
    for k in range(1, len(x)):
        p, q = x[k - 1], x[k]
        if not up:
            if not past(p, low) and past(q, low):
                start = at(k, low)
            if not past(p, mid) and past(q, mid):
                cross = cross_at(k)
            if past(q, high):
                rising.append(cross)
                rises.append(lasted(k, high, start))
                up = True
        else:
            if past(p, high) and not past(q, high):
                start = at(k, high)
            if past(p, mid) and not past(q, mid):
                cross = cross_at(k)
            if not past(q, low):
                falling.append(cross)
                falls.append(lasted(k, low, start))
                up = False
    period = (rising[-1] - rising[0]) / (len(rising) - 1) if len(rising) > 1 else None
    pairs = list(zip(rising, falling[1:] if start_high else falling))
    width = sum((f - r for r, f in pairs), Fr(0)) / len(pairs) if pairs else None
    duty = None if period is None or width is None else width / period
    return {"rising_edges": rising, "falling_edges": falling, "period": period, "width": width,
            "duty_cycle": duty, "rise_times": rises, "fall_times": falls}


hand = train([0, 0, 1, 1, 0, 0, 1, 1, 0, 0], 1, base_level=0.0, top_level=1.0)
assert hand == {"rising_edges": [Fr(3, 2), Fr(11, 2)], "falling_edges": [Fr(7, 2), Fr(15, 2)],
                "period": 4, "width": 2, "duty_cycle": Fr(1, 2),
                "rise_times": [Fr(0.9) - Fr(0.1)] * 2, "fall_times": [Fr(0.9) - Fr(0.1)] * 2}, hand
assert abs(Fr(0.9) - Fr(0.1) - Fr(4, 5)) < Fr(1, 10**16)

cases = []


def num(v):
    return NAN if v is None else float(v)


def add(cid, x, fs, why, tol=TOL, **kw):
    args = {"samples": [float(v) for v in x], "sample_rate": float(fs)}
    args.update({k: float(v) for k, v in kw.items()})
    r = train(x, fs, **kw)
    expected = {k: [num(t) for t in v] if isinstance(v, list) else num(v) for k, v in r.items()}
    cases.append({"id": f"pulse_train_metrics.{cid}", "op": "pulse_train_metrics", "args": args,
                  "expected": expected, "tol": tol, "source": why})


def err(cid, why, **args):
    cases.append({"id": f"pulse_train_metrics.{cid}", "op": "pulse_train_metrics", "args": args,
                  "error": "invalid_argument", "source": why})


square = [0, 0, 1, 1, 0, 0, 1, 1, 0, 0]
add("hand", square, 1, "hand derivation above", base_level=0.0, top_level=1.0)
add("default_levels", square, 2, "levels from the state levels, 1/200 and 199/200 as doubles; "
    "the mid level 1/2 is crossed half way along each edge, exact")
spread = [0.0013 * ((7 * n) % 11) for n in range(48)]
noisy = [v + (1.0 if n % 12 in (3, 4, 5, 6) else 0.0) for n, v in enumerate(spread)]
add("noisy_default_levels", noisy, 1000, "a train of period 12 samples and width 4, each state "
    "spread over 0.013, levels from the state levels, exact")
add("chatter", [0.0, 0.6, 0.4, 0.6, 1.0, 1.0, 0.4, 0.6, 0.0], 1, "crossings that do not reach "
    "the far level are not edges: the last crossing before it is, exact", base_level=0.0,
    top_level=1.0)
add("starts_high", [1, 1, 0, 0, 1, 1, 0, 0, 1], 1, "a record starting high: its first falling "
    "edge has no rising edge before it", base_level=0.0, top_level=1.0)
add("negative", [3.0, 3.0, 1.5, -0.5, -0.75, 2.0, 3.0, 2.25, -1.0, -1.0, 3.0], 4, "pulses from "
    "3 down to -1 at 4 Hz, exact", base_level=3.0, top_level=-1.0)
add("runts", [0.0, 0.8, 0.0, 0.8, 0.0], 1, "pulses that never reach 9/10: no edges, every "
    "metric NaN", base_level=0.0, top_level=1.0)
add("quarter_duty", ([0.0] * 6 + [1.0] * 2) * 5, 8, "5 periods of 8 samples, 2 high: period 1 "
    "s, width 1/4 s", base_level=0.0, top_level=1.0)
ramps = [0.0, 0.25, 0.75, 1.0, 1.0, 0.625, 0.0, 0.125, 0.5, 0.875, 1.0, 0.25, 0.0]
add("ramps", ramps, 3, "unequal ramps: crossings at 1.5, 5 + 1/5, 8 and 10 + 2/3 samples, exact",
    base_level=0.0, top_level=1.0)
add("custom_levels", ramps, 3, "the ramps with 20-30-70 % levels, exact", base_level=0.0,
    top_level=1.0, low=0.2, mid=0.3, high=0.7)
add("on_mid", [0.0, 0.5, 1.0, 0.5, 0.0, 0.5, 1.0], 1, "samples exactly on the mid level count "
    "as above it", base_level=0.0, top_level=1.0)
add("on_low", [0.0, 1.0, 0.1, 0.6, 0.0], 1, "0.1 is on the low level, not below it: the rebound "
    "above the mid level and its fall at 3 + 1/6 are the falling edge", base_level=0.0,
    top_level=1.0)
add("on_high", [0.0, 0.9, 0.5, 0.0], 1, "0.9 is on the high level, so it has reached it: a "
    "rising edge at 5/9 and a falling edge at 2, exact", base_level=0.0, top_level=1.0)
add("starts_on_mid", [0.5, 1.0, 0.0, 0.0, 1.0, 0.0], 1, "the first sample on the mid level "
    "starts the record high: falling edges at 1.5 and 4.5, a rising edge at 3.5", base_level=0.0,
    top_level=1.0)
add("base_given", square, 1, "base 0 given, the top the high state level 199/200 as a double: "
    "the mid level 199/400 is crossed at 1 + 199/400 and 3 + 201/400, exact", base_level=0.0)
add("top_given", square, 1, "top 1 given, the base the low state level 1/200 as a double, exact",
    top_level=1.0)
add("dip_below_low", [0.0, 0.3, 0.05, 0.3, 1.0, 1.0, 0.4, 0.6, 0.0], 1, "the rise starts at the "
    "last upward crossing of 1/10, after the dip, 2 + 1/5, and ends at 3 + 6/7; the fall from "
    "5 + 1/6 to 7 + 5/6 ignores the rebound to 0.6, exact (ADR 0722)", base_level=0.0,
    top_level=1.0)
add("starts_mid_fall", [0.6, 0.0, 1.0, 0.0], 1, "a record starting between 1/2 and 9/10: its "
    "first fall has no crossing of 9/10, so no fall time (ADR 0722)", base_level=0.0,
    top_level=1.0)
add("starts_mid_rise", [0.3, 1.0, 0.0], 1, "a record starting between 1/10 and 1/2: its first "
    "rise has no crossing of 1/10, so no rise time (ADR 0722)", base_level=0.0, top_level=1.0)
add("starts_on_low", [0.1, 1.0, 0.0], 1, "the first sample on 1/10 is not below it, so the "
    "rise left the low region at or before it: no rise time (ADR 0722)", base_level=0.0,
    top_level=1.0)
add("starts_on_high", [0.9, 0.0], 1, "the first sample on 9/10 has reached it, so the fall "
    "starts there: 8/9 of a sample, exact (ADR 0722)", base_level=0.0, top_level=1.0)
add("on_low_rising", [0.0, 0.1, 1.0, 0.0], 1, "a sample on 1/10 partway up starts the rise "
    "there: 8/9 of a sample, exact (ADR 0722)", base_level=0.0, top_level=1.0)
add("two_samples", [0.0, 1.0], 1, "one rising edge, no period", base_level=0.0, top_level=1.0)
big = 1.5 * 2.0**1023
add("huge_scale", [-big, big, big, -big, -big, big], 1, "from -1.5 2^1023 to 1.5 2^1023: the "
    "step overflows, so it is halved, exact", base_level=-big, top_level=big)
tiny = 2.0**-1000
add("tiny_scale", [v * tiny for v in square], 1, "the hand case at 2^-1000, exact",
    tol={"abs": 1e-300, "rel": 1e-12}, base_level=0.0, top_level=tiny)

ok = [0.0, 1.0, 0.0]
err("one_sample", "fewer than two samples", samples=[1.0], sample_rate=1.0)
err("nan_sample", "a NaN sample", samples=[0.0, "nan", 0.0], sample_rate=1.0)
err("inf_sample", "an infinite sample", samples=[0.0, "inf", 0.0], sample_rate=1.0)
err("zero_rate", "sample_rate 0", samples=ok, sample_rate=0.0)
err("flat", "every sample equal: no state levels", samples=[1.0, 1.0, 1.0], sample_rate=1.0)
err("flat_top_given", "every sample equal and the base defaults", samples=[1.0, 1.0, 1.0],
    sample_rate=1.0, top_level=2.0)
err("given_equal", "the given top equals the given base", samples=ok, sample_rate=1.0,
    base_level=1.0, top_level=1.0)
err("nan_base", "base NaN", samples=ok, sample_rate=1.0, base_level="nan")
err("low_zero", "low 0", samples=ok, sample_rate=1.0, low=0.0)
err("mid_above_high", "mid above high", samples=ok, sample_rate=1.0, mid=0.95)
err("high_above_one", "high above 1", samples=ok, sample_rate=1.0, high=1.5)

check = "--check" in sys.argv[1:]
doc = {"schema": 1, "suite": "pulse_train_metrics",
       "description": "Pulse train metrics (conventions: Pulse train metrics; ADRs 0718, "
                      "0722).",
       "cases": cases}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "pulse_train_metrics.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if check:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/pulse_train_metrics.py")
    print(f"{out} is up to date")
else:
    out.write_text(text, encoding="utf-8", newline="\n")
    print(f"wrote {out} ({len(cases)} cases)")
