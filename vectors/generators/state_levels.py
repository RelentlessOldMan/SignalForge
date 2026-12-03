"""Writes vectors/cases/state_levels.json, stdlib only.

State levels by IEEE 181's histogram mode and mean (conventions: State levels; ADR 0717, ADR
0719), in exact rational arithmetic: each sample's bin is floor of its exact fraction of the range
times the bin count; each mode level is the exact centre of its bin, and each mean level the exact
mean of its half's samples' bin centres. The script refuses a sample within 1e-9 of
a bin edge (other than the range's ends), where the library's rounded fraction could fall in the
next bin.

Hand check: x = (0, 0.02, 0.03, 0.45, 1, 0.97, 0.98, 0.99), 10 bins over [0, 1], each 0.1 wide.
Bin 0 holds 0, 0.02 and 0.03; bin 4 holds 0.45; bin 9 holds 0.97, 0.98, 0.99 and 1 (the top of
the range is in the last bin). The lower half is bins 0 to 4, the upper 5 to 9; their fullest
bins are 0 and 9, centred at 0.05 and 0.95. By the mean, the lower half's centres are 0.05 three
times and 0.45 once, mean 0.15; the upper half's are all 0.95.

Run from the repo root: python vectors/generators/state_levels.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import math
import pathlib
import sys
from fractions import Fraction as Fr

TOL = {"abs": 1e-12, "rel": 1e-12}


def levels(x, bins=100, method="mode"):
    x = [Fr(v) for v in x]
    a, b = min(x), max(x)
    counts = [0] * bins
    for v in x:
        u = (v - a) / (b - a) * bins
        if v not in (a, b):
            assert abs(u - round(u)) > Fr(1, 10**9), f"{float(v)} is on a bin edge"
        counts[min(math.floor(u), bins - 1)] += 1
    if method == "mean":
        halves = (range(bins // 2), range((bins + 1) // 2, bins))
        return [a + sum(counts[k] * Fr(2 * k + 1, 2 * bins) for k in h) / sum(counts[k] for k in h)
                * (b - a) for h in halves]
    k_low = max(range(bins // 2), key=lambda j: (counts[j], -j))
    k_high = max(range((bins + 1) // 2, bins), key=lambda j: (counts[j], j))
    return [a + Fr(2 * k + 1, 2 * bins) * (b - a) for k in (k_low, k_high)]


cases = []


def add(cid, x, why, tol=TOL, **kw):
    args = {"samples": [float(v) for v in x], **kw}
    lo, hi = levels(x, **kw)
    cases.append({"id": f"state_levels.{cid}", "op": "state_levels", "args": args,
                  "expected": {"low": float(lo), "high": float(hi)}, "tol": tol,
                  "source": why})


def err(cid, why, **args):
    cases.append({"id": f"state_levels.{cid}", "op": "state_levels", "args": args,
                  "error": "invalid_argument", "source": why})


add("hand", [0.0, 0.02, 0.03, 0.45, 1.0, 0.97, 0.98, 0.99], "hand derivation above", bins=10)
# a two-state record with a fixed spread on each state, 0.0013 apart, away from every bin edge
spread = [0.0013 * ((7 * n) % 11) for n in range(40)]
square = [v for n, v in enumerate(spread) if n < 20] + [1.0 + v for n, v in enumerate(spread)
                                                         if n >= 20]
add("default_bins", square, "100 bins over a record of two states 1 apart, each spread over "
    "0.013: the modal bins' centres, exact")
add("modal_not_mean", [0.0, 0.31, 0.32, 0.33, 0.34, 0.9, 0.95, 1.0], "the lower half's fullest "
    "bin is 1 (4 samples), not the one holding the minimum, exact", bins=4)
add("ties_go_outward", [0.0, 0.0, 0.3, 0.3, 0.6, 0.6, 1.0, 1.0], "2 samples in each of the 4 "
    "bins: low takes the lowest bin and high the highest, exact", bins=4)
add("odd_bins", [0.0, 1.5, 1.5, 1.5, 3.0], "3 bins: the middle bin, though fullest, is in "
    "neither half, exact", bins=3)
add("negative", [-5.0, -4.9, -4.8, -3.2, -2.1, -2.0, -2.05], "every sample negative, exact",
    bins=6)
add("two_samples", [3.0, -1.0], "two samples, 2 bins: the centres of the two halves, exact",
    bins=2)
add("many_bins", [0.0, 0.0, 0.5003, 1.0, 1.0, 1.0], "1000 bins: the extremes' bins, exact",
    bins=1000)
big = 1.5 * 2.0**1023
add("huge_span", [-big, -big, 0.25 * big, big], "from -1.5 2^1023 to 1.5 2^1023: the span "
    "overflows, so it is halved, exact", bins=4)
tiny = 2.0**-1000
add("tiny_scale", [0.0, 3 * tiny, 1 * tiny, 10 * tiny, 9.5 * tiny], "samples near 2^-1000, "
    "exact", bins=4)
hand = [0.0, 0.02, 0.03, 0.45, 1.0, 0.97, 0.98, 0.99]
assert levels(hand, bins=10, method="mean") == [Fr(3, 20), Fr(19, 20)]
add("mean_hand", hand, "hand derivation above, by the mean", bins=10, method="mean")
add("mean_default_bins", square, "the two-state record by the mean of 100 bins, exact",
    method="mean")
add("mean_odd_bins", [0.0, 0.1, 0.3, 0.5, 0.7, 0.95, 1.0], "5 bins by the mean: 0.5 is in the "
    "middle bin, in neither half; the levels 1/6 and 5/6, exact", bins=5, method="mean")
add("mean_negative", [-5.0, -4.9, -4.8, -3.2, -2.1, -2.0, -2.05], "every sample negative, by "
    "the mean, exact", bins=6, method="mean")
add("mean_huge_span", [-big, -big, -0.25 * big, big], "from -1.5 2^1023 to 1.5 2^1023 by the "
    "mean: the span overflows, so it is halved, exact", bins=4, method="mean")
add("mode_named", hand, "the hand case with the method named, as the default", bins=10,
    method="mode")

ok = [0.0, 1.0]
err("flat", "every sample equal", samples=[1.0, 1.0, 1.0])
err("one_sample", "one sample", samples=[1.0])
err("empty", "no samples", samples=[])
err("nan_sample", "a NaN sample", samples=[0.0, "nan", 1.0])
err("inf_sample", "an infinite sample", samples=[0.0, "inf"])
err("one_bin", "bins 1", samples=ok, bins=1)
err("zero_bins", "bins 0", samples=ok, bins=0)
err("negative_bins", "bins -4", samples=ok, bins=-4)
err("bad_method", "method median", samples=ok, method="median")

check = "--check" in sys.argv[1:]
doc = {"schema": 1, "suite": "state_levels",
       "description": "State levels by the histogram mode and mean (conventions: State levels; "
       "ADR 0717, ADR 0719).",
       "cases": cases}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "state_levels.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if check:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/state_levels.py")
    print(f"{out} is up to date")
else:
    out.write_text(text, encoding="utf-8", newline="\n")
    print(f"wrote {out} ({len(cases)} cases)")
