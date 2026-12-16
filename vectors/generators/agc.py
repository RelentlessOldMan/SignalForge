"""Writes vectors/cases/agc.json, stdlib only.

Feedback automatic gain control (conventions: Synchronization, Automatic gain control;
ADR 0922): with gain g[0] = gain, each sample is

    y[n] = g[n] x[n],    g[n+1] = min(max(g[n] + rate (reference - |y[n]|), 0), max_gain),

the upper limit only when max_gain is given. The result holds the y[n] (complex) and the g[n].

Expected values come from closed forms where there are any: a constant envelope a with the
limits never reached gives g[n] = R/a + (g0 - R/a)(1 - rate a)^n; with an upper limit that the
gain approaches from below, g[n] = min(that, max_gain). Small cases are worked by hand. The rest
run the recursion above, one step at a time, with math.hypot for |y|.

Run from the repo root: python vectors/generators/agc.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import math
import pathlib
import sys

cases = []


def run(x, rate, reference, gain, max_gain):
    g, ys, gs = gain, [], []
    for v in x:
        v = complex(v)
        y = complex(g * v.real, g * v.imag)
        ys.append(y)
        gs.append(g)
        g = g + rate * (reference - math.hypot(y.real, y.imag))
        g = max(g, 0.0)
        if max_gain is not None:
            g = min(g, max_gain)
    return ys, gs


def add(cid, x, rate, why, reference=None, gain=None, max_gain=None, gains=None):
    ys, gs = run(
        x,
        rate,
        1.0 if reference is None else reference,
        1.0 if gain is None else gain,
        max_gain,
    )
    if gains is not None:
        assert len(gains) == len(gs), cid
        for a, b in zip(gs, gains, strict=True):
            assert abs(a - b) <= 1e-12 * max(1.0, abs(b)), (cid, a, b)
    args = {"samples": x, "rate": rate}
    if any(isinstance(v, complex) for v in x):
        args["samples"] = {
            "re": [complex(v).real for v in x],
            "im": [complex(v).imag for v in x],
        }
    for k, v in (("reference", reference), ("gain", gain), ("max_gain", max_gain)):
        if v is not None:
            args[k] = v
    cases.append(
        {
            "id": f"agc.{cid}",
            "op": "agc",
            "args": args,
            "expected": {
                "samples": {"re": [y.real for y in ys], "im": [y.imag for y in ys]},
                "gains": gs,
            },
            "tol": {"abs": 1e-12, "rel": 1e-12},
            "source": why,
        }
    )


c = complex(0.3, -0.4)
add(
    "constant_closed_form",
    [c] * 40,
    0.2,
    "closed form: |x| = 0.5, R = 1, rate 0.2, g0 = 1 gives g[n] = 2 - 0.9^n",
    gains=[2 - 0.9**n for n in range(40)],
)
add(
    "upper_limit",
    [c] * 20,
    0.2,
    "closed form: as constant_closed_form, held at 1.5 from n = 7 (0.9^7 < 0.5 < 0.9^6)",
    max_gain=1.5,
    gains=[min(2 - 0.9**n, 1.5) for n in range(20)],
)
add(
    "from_above",
    [2.0] * 30,
    0.05,
    "closed form: |x| = 2, R = 3, rate 0.05, g0 = 4 gives g[n] = 1.5 + 2.5 (0.9)^n",
    reference=3.0,
    gain=4.0,
    gains=[1.5 + 2.5 * 0.9**n for n in range(30)],
)
add(
    "floor",
    [1.0, -1.0, 2.0, 0.5],
    3.0,
    "by hand: R = 0, g0 = 1: g1 = 1 + 3 (0 - 1) = -2, floored to 0, and 0 from then on",
    reference=0.0,
    gains=[1.0, 0.0, 0.0, 0.0],
)
add(
    "rate_zero",
    [0.5, -2.0, complex(0, 3)],
    0.0,
    "by hand: rate 0 holds g0 = 2.5",
    gain=2.5,
    gains=[2.5, 2.5, 2.5],
)
add(
    "zero_gain_start",
    [1.0, 1.0, 1.0],
    0.5,
    "by hand: g0 = 0, R = 2: g = 0, 0 + 0.5 (2 - 0) = 1, 1 + 0.5 (2 - 1) = 1.5",
    reference=2.0,
    gain=0.0,
    gains=[0.0, 1.0, 1.5],
)
add("empty", [], 0.1, "by hand: no samples, no gains", gains=[])
burst = [0.05 * math.cos(0.3 * n) for n in range(60)] + [
    4.0 * math.sin(0.7 * n + 0.2) for n in range(60)
]
add(
    "burst",
    burst,
    0.02,
    "recursion; a weak tone, then a strong one, with an upper limit of 50",
    gain=10.0,
    max_gain=50.0,
)
z = [
    complex(math.cos(1.3 * n) * (1 + 0.5 * math.sin(0.1 * n)), math.sin(0.9 * n))
    for n in range(50)
]
add("complex", z, 0.1, "recursion; complex samples", reference=0.7)

ok = {"samples": [1.0, 2.0], "rate": 0.1}
for cid, change, why in (
    ("samples_nan", {"samples": [1.0, "nan"]}, "a NaN sample"),
    ("samples_inf", {"samples": ["inf"]}, "an infinite sample"),
    ("rate_negative", {"rate": -0.1}, "a negative rate"),
    ("rate_nan", {"rate": "nan"}, "a NaN rate"),
    ("reference_negative", {"reference": -1.0}, "a negative reference"),
    ("reference_inf", {"reference": "inf"}, "an infinite reference"),
    ("gain_negative", {"gain": -0.5}, "a negative gain"),
    ("max_gain_zero", {"max_gain": 0.0}, "max_gain 0"),
    ("max_gain_inf", {"max_gain": "inf"}, "an infinite max_gain"),
    ("gain_above_max", {"gain": 3.0, "max_gain": 2.0}, "the start above the limit"),
    (
        "samples_before_rate",
        {"samples": ["nan"], "rate": -1.0},
        "both bad: samples checked first",
    ),
    (
        "rate_before_reference",
        {"rate": -1.0, "reference": -1.0},
        "both bad: rate checked before reference",
    ),
    (
        "reference_before_gain",
        {"reference": -1.0, "gain": -1.0},
        "both bad: reference checked before gain",
    ),
    (
        "gain_before_max_gain",
        {"gain": -1.0, "max_gain": 0.0},
        "both bad: gain checked before max_gain",
    ),
):
    cases.append(
        {
            "id": f"agc.{cid}",
            "op": "agc",
            "args": {**ok, **change},
            "error": "invalid_argument",
            "source": why,
        }
    )

doc = {
    "schema": 1,
    "suite": "agc",
    "description": (
        "Automatic gain control (conventions: Synchronization, Automatic gain control; ADR 0922)."
    ),
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "agc.json"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(json.dumps(doc)):
        sys.exit(f"{out} is out of date: run python vectors/generators/agc.py")
    print(f"{out} is up to date")
    sys.exit(0)
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
out.write_text(
    head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n", encoding="utf-8", newline="\n"
)
print(f"wrote {out} ({len(cases)} cases)")
