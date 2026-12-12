"""Writes vectors/cases/spectral_shape.json in exact fractions, stdlib only.

The PSD is a step density, constant over each bin (conventions: Spectra, Spectral skewness and
kurtosis; ADR 0126). The generator integrates the raw moments E f^j piece by piece with
Fractions, then expands them binomially about the centroid. That route differs from the
libraries', which integrate about the centroid directly. Hand-known values (the uniform
distribution's 0 and 9/5) are asserted exactly.

Run from the repo root: python vectors/generators/spectral_shape.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import math
import pathlib
import sys
from fractions import Fraction as F
from math import comb

TOL = {"abs": 1e-12, "rel": 1e-11}
cases = []


def central(freqs, psd, band=None, span=None):
    delta = F(freqs[1]) - F(freqs[0])
    left = [F(f) - delta / 2 for f in freqs]
    right = [F(f) + delta / 2 for f in freqs]
    if span is not None:
        left = [max(x, F(span[0])) for x in left]
        right = [min(x, F(span[1])) for x in right]
    lo, hi = (left[0], right[-1]) if band is None else (F(band[0]), F(band[1]))
    raw = [F(0)] * 5
    for f_l, f_r, p in zip(left, right, psd):
        d = F(p) * delta / (f_r - f_l)
        a, b = max(f_l, lo), min(f_r, hi)
        if b <= a:
            continue
        for j in range(5):
            raw[j] += d * (b ** (j + 1) - a ** (j + 1)) / (j + 1)
    e = [r / raw[0] for r in raw]
    c = e[1]
    return [sum(comb(j, i) * e[i] * (-c) ** (j - i) for i in range(j + 1)) for j in range(5)]


def case(cid, args, why, skew=None, kurt=None, scale=0):
    """``scale``: the frequencies are times 2^scale, so m_j is divided by 2^(j scale), exactly,
    leaving the scale-free shape for floats to hold."""
    m = central(args["frequencies"], args["psd"], args.get("band"), args.get("span"))
    m = [mj / F(2) ** (j * scale) for j, mj in enumerate(m)]
    k = m[4] / (m[2] * m[2])
    if skew is not None:
        assert m[3] == skew, (cid, m[3])
    if kurt is not None:
        assert k == kurt, (cid, k)
    cases.append({"id": f"spectral_shape.{cid}", "op": "spectral_shape", "args": args,
                  "expected": {"skewness": float(m[3]) / math.sqrt(float(m[2])) ** 3,
                               "kurtosis": float(k)},
                  "tol": TOL, "source": why})


def err(cid, args, why):
    cases.append({"id": f"spectral_shape.{cid}", "op": "spectral_shape", "args": args,
                  "error": "invalid_argument", "source": why})


F4 = [0.0, 1.0, 2.0, 3.0]
case("flat", {"frequencies": F4, "psd": [1.0] * 4},
     "flat over [-0.5, 3.5] is uniform: skewness 0, kurtosis 9/5", 0, F(9, 5))
case("single_bin", {"frequencies": F4, "psd": [0.0, 3.0, 0.0, 0.0]},
     "one bin is uniform over its width: skewness 0, kurtosis 9/5", 0, F(9, 5))
case("two_ends", {"frequencies": F4, "psd": [1.0, 0.0, 0.0, 1.0]},
     "bins at 0 and 3 cover offsets 1 to 2 either side of the centroid 1.5: skewness 0; "
     "m2 = (2^3 - 1)/3 = 7/3, m4 = (2^5 - 1)/5 = 31/5, kurtosis (31/5) / (49/9) = 279/245",
     0, F(279, 245))
case("leaning_low", {"frequencies": F4, "psd": [4.0, 2.0, 1.0, 1.0]},
     "power falls with frequency, so the tail is high: skewness positive")
case("leaning_high", {"frequencies": F4, "psd": [1.0, 1.0, 2.0, 4.0]},
     "the mirror of leaning_low: the same kurtosis, the skewness negated")
case("cut_band", {"frequencies": F4, "psd": [1.0] * 4, "band": [0.0, 2.0]},
     "flat, band [0, 2] is uniform: skewness 0, kurtosis 9/5", 0, F(9, 5))
case("span_clipped", {"frequencies": F4, "psd": [2.0, 1.0, 1.0, 3.0], "span": [0.0, 3.0]},
     "span (0, 3) halves bins 0 and 3 at doubled density; uneven ends")
case("offset_axis", {"frequencies": [1000.0, 1001.0, 1002.0], "psd": [1.0, 4.0, 2.0]},
     "an uneven three-bin PSD far from zero")
case("leaning_low_huge", {"frequencies": [math.ldexp(f, 540) for f in F4],
                          "psd": [4.0, 2.0, 1.0, 1.0]},
     "leaning_low with the frequencies times 2^540: the same shape; (f - c)^3 and higher pass "
     "the doubles", scale=540)
case("flat_tiny", {"frequencies": [math.ldexp(f, -540) for f in F4], "psd": [1.0] * 4},
     "flat with the frequencies times 2^-540 is uniform: skewness 0, kurtosis 9/5; (f - c)^3 "
     "and higher underflow", 0, F(9, 5), scale=-540)
case("leaning_high_past_fifth", {"frequencies": [math.ldexp(f, 210) for f in F4],
                                 "psd": [1.0, 1.0, 2.0, 4.0]},
     "leaning_high with the frequencies times 2^210: (f - c)^5 passes the doubles, the cube "
     "does not", scale=210)
case("offset_axis_psd_huge", {"frequencies": [1000.0, 1001.0, 1002.0],
                             "psd": [math.ldexp(v, 1018) for v in [1.0, 4.0, 2.0]]},
     "offset_axis with the PSD times 2^1018: the same shape; the density times the powers of "
     "(f - c) passes the doubles (ADR 0694)")
case("leaning_low_psd_tiny", {"frequencies": F4, "psd": [math.ldexp(v, -1062) for v in
                                                     [4.0, 2.0, 1.0, 1.0]]},
     "leaning_low with the PSD times 2^-1062, subnormal: the same shape (ADR 0694)")
case("tiny_bins_tiny_psd", {"frequencies": [0.0, 2.0**-60],
                            "psd": [math.ldexp(1 + 2.0**-30, -1000),
                                    math.ldexp(2 + 2.0**-20, -1000)]},
     "two bins 2^-60 Hz wide on a PSD near 2^-1000, whose bin powers are subnormal: the "
     "densities are not formed from them (ADR 0813)", scale=-60)

err("band_reversed", {"frequencies": F4, "psd": [1.0] * 4, "band": [2.0, 1.0]},
    "band low must be below band high")
err("no_power", {"frequencies": F4, "psd": [0.0, 0.0, 1.0, 0.0], "band": [-0.5, 1.5]},
    "the band has no power")
err("one_bin", {"frequencies": [0.0], "psd": [1.0]}, "need at least two bins")

doc = {
    "schema": 1,
    "suite": "spectral_shape",
    "description": "Spectral skewness and kurtosis (conventions: Spectra, Spectral skewness and "
    "kurtosis; ADR 0126).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "spectral_shape.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/spectral_shape.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
