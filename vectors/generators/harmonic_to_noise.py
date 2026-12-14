"""Writes vectors/cases/harmonic_to_noise.json, stdlib only.

Each case lists by hand which bins are harmonic (conventions: Spectra, Harmonic-to-noise ratio;
ADR 0143). The generator sums the bin powers `psd·Δ` of each set in Fractions and checks the
listed bins against the rule `m = ⌊f/f0 + 1/2⌋ ≥ 1`, `|f − m·f0| ≤ half_width`.

Run from the repo root: python vectors/generators/harmonic_to_noise.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import math
import pathlib
import sys
from fractions import Fraction as F

TOL = {"abs": 1e-12, "rel": 1e-12}
FREQS = [10.0 * k for k in range(10)]  # 0..90 Hz, spacing 10
cases = []


def decibels(x):
    """10 log10 of a positive Fraction, from its integer parts when it is past the doubles."""
    if F(2) ** -1022 <= x < F(2) ** 1024:
        return 10 * math.log10(x)
    return 10 * (math.log10(x.numerator) - math.log10(x.denominator))


def flt(x):
    """A positive Fraction as a double, inf past the largest."""
    return "inf" if x >= F(2) ** 1024 else float(x)


def case(cid, psd, f0, half_width, harmonic_bins, why, freqs=FREQS, tol=TOL):
    delta = (F(freqs[-1]) - F(freqs[0])) / (len(freqs) - 1)
    rule = []
    for k, f in enumerate(freqs):
        m = math.floor(F(f) / F(f0) + F(1, 2))
        if m >= 1 and abs(F(f) - m * F(f0)) <= F(half_width):
            rule.append(k)
    assert rule == harmonic_bins, (cid, rule, harmonic_bins)
    harmonic = sum((F(psd[k]) * delta for k in harmonic_bins), F(0))
    noise = sum((F(p) * delta for k, p in enumerate(psd) if k not in harmonic_bins), F(0))
    if noise == 0:
        ratio, db = "inf", "inf"
    elif harmonic == 0:
        ratio, db = 0.0, "-inf"
    else:
        ratio, db = flt(harmonic / noise), decibels(harmonic / noise)
    args = {"frequencies": freqs, "psd": psd, "fundamental": f0, "half_width": half_width}
    cases.append({"id": f"harmonic_to_noise.{cid}", "op": "harmonic_to_noise", "args": args,
                  "expected": {"harmonic": float(harmonic), "noise": float(noise),
                               "ratio": ratio, "ratio_db": db},
                  "tol": tol, "source": why})


def err(cid, args, why):
    full = {"frequencies": FREQS, "psd": [1.0] * 10, "fundamental": 30.0, "half_width": 0.0}
    full.update(args)
    cases.append({"id": f"harmonic_to_noise.{cid}", "op": "harmonic_to_noise", "args": full,
                  "error": "invalid_argument", "source": why})


MIX = [1.0, 1.0, 1.0, 4.0, 1.0, 1.0, 2.0, 1.0, 1.0, 3.0]
case("exact", MIX, 30.0, 0.0, [3, 6, 9],
     "bins at 30, 60, 90 Hz: harmonic (4 + 2 + 3)·10 = 90, noise 7·10 = 70, ratio 9/7")
case("wide", MIX, 30.0, 10.0, [2, 3, 4, 5, 6, 7, 8, 9],
     "within 10 Hz of 30, 60, 90 is every bin from 20 Hz up; DC and 10 Hz are noise "
     "(10 Hz rounds to order 0): harmonic 14·10, noise 2·10, ratio 7")
case("between_bins", [1.0] * 10, 25.0, 4.0, [5],
     "f0 = 25 Hz: only 50 Hz is within 4 Hz of a harmonic (30, 70, 80 are 5 Hz off): "
     "harmonic 10, noise 90, ratio 1/9")
case("no_noise", [0.0, 0.0, 0.0, 4.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0], 30.0, 0.0, [3, 6, 9],
     "all power on harmonics: ratio and dB +inf")
case("no_harmonic", [5.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0], 30.0, 0.0, [3, 6, 9],
     "power only at DC and 70 Hz: ratio 0, dB -inf")

HUGE = [2.0**-1000] * 3 + [2.0**1000] + [2.0**-1000] * 2 + [2.0**1000] + [2.0**-1000] * 2 + [2.0**1000]
case("ratio_huge", HUGE, 30.0, 0.0, [3, 6, 9],
     "2^1000 on the harmonics, 2^-1000 elsewhere: ratio (3/7) 2^2000, past the doubles (ADR 0809)")
case("ratio_vanishing", [1 / v for v in HUGE], 30.0, 0.0, [3, 6, 9],
     "the reverse: ratio (3/7) 2^-2000, 0 as a double (ADR 0809)")
TINY = {"frequencies": [0.0, 2.0**-60], "psd": [math.ldexp(1 + 2.0**-30, -1000),
                                                math.ldexp(2 + 2.0**-20, -1000)]}
TINY_TOL = {"abs": 1e-323, "rel": 1e-12}
case("tiny_bins_tiny_psd", TINY["psd"], 2.0**-60, 0.0, [1],
     "by hand in exact fractions: two bins 2^-60 Hz wide on a PSD near 2^-1000, whose bin powers are subnormal: the densities and the ratios are not formed from them (ADR 0815); bin 1 is the fundamental and bin 0 noise, "
     "so the ratio is b/a", freqs=TINY["frequencies"], tol=TINY_TOL)
case("fundamental_subnormal", [1.0] * 10, 2.0**-1074, 0.0, list(range(1, 10)),
     "f0 = 2^-1074 divides every bin 10k exactly, so bins 1 to 9 are harmonics and DC noise: "
     "ratio 9; f/f0 passed the doubles, and f0/2 rounded to 0 so half_width 0 was refused "
     "(ADR 0824)")
B = 2.0**1021
case("multiple_past_the_doubles", [2.0**-30] * 8, 2.0**1023, 1.5 * B, [3, 4, 5, 7],
     "bins k 2^1021 to 1.75 2^1023, f0 = 2^1023, half_width 1.5 2^1021: bins 3, 4, 5 lie 2^1021 "
     "or less from f0, bin 7 2^1021 from 2 f0 = 2^1024, past the doubles; bins 2 and 6 are 2^1022 "
     "from theirs; psd 2^-30, so the total is 2^994: ratio 1 (ADR 0824)", freqs=[k * B for k in range(8)])

err("silent", {"psd": [0.0] * 10}, "the spectrum has no power")
err("half_width_half_f0", {"half_width": 15.0}, "half_width must be below f0/2")
err("negative_half_width", {"half_width": -1.0}, "half_width must be >= 0")
err("zero_fundamental", {"fundamental": 0.0}, "fundamental must be > 0")
err("length_mismatch", {"psd": [1.0] * 9}, "psd is shorter than frequencies")
err("uneven", {"frequencies": [0.0, 10.0, 20.0, 30.0, 40.0, 50.0, 60.0, 70.0, 80.0, 95.0]},
    "frequencies must be evenly spaced")
err("negative_psd", {"psd": [1.0] * 9 + [-1.0]}, "psd must be non-negative")

doc = {
    "schema": 1,
    "suite": "harmonic_to_noise",
    "description": "Harmonic-to-noise ratio (conventions: Spectra, Harmonic-to-noise ratio; "
    "ADR 0143).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "harmonic_to_noise.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/harmonic_to_noise.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
