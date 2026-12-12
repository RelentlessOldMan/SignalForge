"""Writes vectors/cases/band_energy_ratio.json, stdlib only.

The low and high powers are the band's step density integrated below and above the split
(conventions: Spectra, Band energy ratio; ADR 0134). The generator computes both in exact
Fractions and asserts each against a hand value. Only the dB is taken in floating point.

Run from the repo root: python vectors/generators/band_energy_ratio.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import math
import pathlib
import sys
from fractions import Fraction as F

TOL = {"abs": 1e-12, "rel": 1e-12}
cases = []


def powers(freqs, psd, split, band=None, span=None):
    delta = F(freqs[1]) - F(freqs[0])
    left = [F(f) - delta / 2 for f in freqs]
    right = [F(f) + delta / 2 for f in freqs]
    if span is not None:
        left = [max(x, F(span[0])) for x in left]
        right = [min(x, F(span[1])) for x in right]
    lo, hi = (left[0], right[-1]) if band is None else (F(band[0]), F(band[1]))
    s = F(split)
    low = high = F(0)
    for f_l, f_r, p in zip(left, right, psd):
        d = F(p) * delta / (f_r - f_l)
        low += d * max(min(f_r, s) - max(f_l, lo), F(0))
        high += d * max(min(f_r, hi) - max(f_l, s), F(0))
    return low, high


def decibels(x):
    """10 log10 of a positive Fraction, from its integer parts when it is past the doubles."""
    if F(2) ** -1022 <= x < F(2) ** 1024:
        return 10 * math.log10(x)
    return 10 * (math.log10(x.numerator) - math.log10(x.denominator))


def flt(x):
    """A positive Fraction as a double, inf past the largest."""
    return "inf" if x >= F(2) ** 1024 else float(x)


def case(cid, args, low, high, why, tol=TOL):
    got = powers(args["frequencies"], args["psd"], args["split"], args.get("band"),
                 args.get("span"))
    assert got == (low, high), (cid, got, low, high)
    if low == 0:
        ratio, db = "inf", "inf"
    elif high == 0:
        ratio, db = 0.0, "-inf"
    else:
        ratio, db = flt(high / low), decibels(high / low)
    cases.append({"id": f"band_energy_ratio.{cid}", "op": "band_energy_ratio", "args": args,
                  "expected": {"low": float(low), "high": float(high), "ratio": ratio,
                               "ratio_db": db},
                  "tol": tol, "source": why})


def err(cid, args, why):
    cases.append({"id": f"band_energy_ratio.{cid}", "op": "band_energy_ratio", "args": args,
                  "error": "invalid_argument", "source": why})


F4 = [0.0, 1.0, 2.0, 3.0]
RAMP = [1.0, 2.0, 3.0, 4.0]
case("flat", {"frequencies": F4, "psd": [2.0] * 4, "split": 1.5}, F(4), F(4),
     "flat split in the middle: 4 and 4, ratio 1, 0 dB")
case("ramp_between_bins", {"frequencies": F4, "psd": RAMP, "split": 1.5}, F(3), F(7),
     "split at the edge between bins 1 and 2: 1 + 2 and 3 + 4")
case("ramp_inside_bin", {"frequencies": F4, "psd": RAMP, "split": 2.0}, F(9, 2), F(11, 2),
     "split at bin 2's center: 1 + 2 + 3/2 and 3/2 + 4")
case("spaced", {"frequencies": [10.0, 30.0, 50.0, 70.0], "psd": RAMP, "split": 40.0},
     F(60), F(140), "the ramp on 20 Hz bins split at 40 Hz: 20 x 3 and 20 x 7")
case("cut_band", {"frequencies": F4, "psd": RAMP, "split": 1.0, "band": [0.25, 3.0]},
     F(5, 4), F(6), "band [0.25, 3], split 1: 1 x 1/4 + 2 x 1/2 and 2 x 1/2 + 3 + 4 x 1/2")
case("ratio_huge", {"frequencies": F4, "psd": [2.0**-1000] * 2 + [2.0**1000] * 2, "split": 1.5},
     F(2) ** -999, F(2) ** 1001, "2^-1000 below and 2^1000 above: ratio 2^2000, past the doubles, "
     "20000 log10(2) dB (ADR 0809)")
case("ratio_vanishing", {"frequencies": F4, "psd": [2.0**1000] * 2 + [2.0**-1000] * 2,
                         "split": 1.5},
     F(2) ** 1001, F(2) ** -999, "the reverse: ratio 2^-2000, 0 as a double, -20000 log10(2) dB "
     "(ADR 0809)")
case("ratio_subnormal", {"frequencies": F4, "psd": [3.0, 3.0, 2.0**-1060, 2.0**-1060],
                         "split": 1.5},
     F(6), F(2) ** -1059, "ratio 2^-1060/3, subnormal, so the quotient keeps 14 bits; dB from "
     "the exact ratio (ADR 0809)")
case("span_clipped", {"frequencies": F4, "psd": [2.0, 1.0, 1.0, 2.0], "split": 0.25,
                      "span": [0.0, 3.0]}, F(1), F(5),
     "span (0, 3): bin 0 is [0, 1/2] at density 4; split 1/4: 4 x 1/4 and 4 x 1/4 + 1 + 1 + "
     "4 x 1/2")
case("no_low_power", {"frequencies": F4, "psd": [0.0, 0.0, 3.0, 4.0], "split": 1.5}, F(0),
     F(7), "nothing below the split: ratio and dB +inf")
case("no_high_power", {"frequencies": F4, "psd": [1.0, 2.0, 0.0, 0.0], "split": 1.5}, F(3),
     F(0), "nothing above the split: ratio 0, dB -inf")

TINY = {"frequencies": [0.0, 2.0**-60], "psd": [math.ldexp(1 + 2.0**-30, -1000),
                                                math.ldexp(2 + 2.0**-20, -1000)]}
TINY_TOL = {"abs": 1e-323, "rel": 1e-12}
_A, _B = (F(p) for p in TINY["psd"])
case("tiny_bins_tiny_psd", {**TINY, "split": 2.0**-61}, _A * F(1, 2**60), _B * F(1, 2**60),
     "by hand in exact fractions: two bins 2^-60 Hz wide on a PSD near 2^-1000, whose bin powers are subnormal: the densities and the ratios are not formed from them (ADR 0815); split at the edge between the bins, so low "
     "and high are a and b times 2^-60, ratio b/a", tol=TINY_TOL)

err("split_at_edge", {"frequencies": F4, "psd": RAMP, "split": -0.5},
    "split must be strictly inside the band")
err("split_outside_band", {"frequencies": F4, "psd": RAMP, "split": 3.2, "band": [0.0, 3.0]},
    "split 3.2 is above the band [0, 3]")
err("no_power", {"frequencies": F4, "psd": [0.0] * 4, "split": 1.5}, "the band has no power")
err("band_outside", {"frequencies": F4, "psd": RAMP, "split": 1.5, "band": [0.0, 4.0]},
    "band [0, 4] leaves the spectrum [-0.5, 3.5]")

doc = {
    "schema": 1,
    "suite": "band_energy_ratio",
    "description": "Band energy ratio (conventions: Spectra, Band energy ratio; ADR 0134).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "band_energy_ratio.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/band_energy_ratio.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
