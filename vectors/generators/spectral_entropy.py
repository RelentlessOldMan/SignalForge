"""Writes vectors/cases/spectral_entropy.json, stdlib only.

The entropy is the differential entropy of the band's step density normalized to unit power
(conventions: Spectra, Spectral entropy; ADR 0128). Shares and densities are exact Fractions,
and the logs are taken once each. The generator uses entropy = ln power - sum q_k ln d_k, a
different algebra from the libraries'. Hand-known entropy bandwidths are asserted exactly in
Fractions before any log: a flat band's W, a single bin's width, and two equal bins' 2.

Run from the repo root: python vectors/generators/spectral_entropy.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import math
import pathlib
import sys
from fractions import Fraction as F

TOL = {"abs": 1e-12, "rel": 1e-12}
cases = []


def pieces(freqs, psd, band=None, span=None):
    delta = F(freqs[1]) - F(freqs[0])
    left = [F(f) - delta / 2 for f in freqs]
    right = [F(f) + delta / 2 for f in freqs]
    if span is not None:
        left = [max(x, F(span[0])) for x in left]
        right = [min(x, F(span[1])) for x in right]
    lo, hi = (left[0], right[-1]) if band is None else (F(band[0]), F(band[1]))
    out = []
    for f_l, f_r, p in zip(left, right, psd):
        a, b = max(f_l, lo), min(f_r, hi)
        if b > a:
            out.append((b - a, F(p) * delta / (f_r - f_l)))
    return out, hi - lo


def ln(x):
    """The natural log of a positive Fraction, from its integer parts past the doubles."""
    if F(2) ** -1022 <= x < F(2) ** 1024:
        return math.log(x)
    return math.log(x.numerator) - math.log(x.denominator)


def case(cid, args, why, flat_width=None, tol=TOL):
    ps, width = pieces(args["frequencies"], args["psd"], args.get("band"), args.get("span"))
    power = sum(w * d for w, d in ps)
    live = [(w * d / power, d) for w, d in ps if d > 0]
    if flat_width is not None:
        # Flat over a total width t: every live density is power / t, so the bandwidth is t.
        assert all(d == power / flat_width for _, d in live), cid
    if flat_width is None:
        h = ln(power) - sum(float(q) * ln(d) for q, d in live)
        bw = math.exp(h)
        normalized = bw / float(width)
    else:
        bw = "inf" if flat_width >= F(2) ** 1024 else float(flat_width)
        h = ln(flat_width)
        normalized = float(flat_width / width)
    cases.append({"id": f"spectral_entropy.{cid}", "op": "spectral_entropy", "args": args,
                  "expected": {"entropy": h, "entropy_bandwidth": bw,
                               "normalized": normalized},
                  "tol": tol, "source": why})


def err(cid, args, why):
    cases.append({"id": f"spectral_entropy.{cid}", "op": "spectral_entropy", "args": args,
                  "error": "invalid_argument", "source": why})


F4 = [0.0, 1.0, 2.0, 3.0]
case("flat", {"frequencies": F4, "psd": [2.0] * 4},
     "flat over a width of 4: entropy ln 4, bandwidth 4, normalized 1", F(4))
case("single_bin", {"frequencies": F4, "psd": [0.0, 5.0, 0.0, 0.0]},
     "all power flat in one bin of width 1: entropy 0, bandwidth 1, normalized 1/4", F(1))
case("two_ends", {"frequencies": F4, "psd": [1.0, 0.0, 0.0, 1.0]},
     "two equal bins of width 1: entropy ln 2, bandwidth 2, normalized 1/2", F(2))
case("narrow_bins", {"frequencies": [0.0, 0.25, 0.5, 0.75], "psd": [0.0, 1.0, 0.0, 0.0]},
     "one bin of width 1/4: entropy ln(1/4) < 0, bandwidth 1/4, normalized 1/4", F(1, 4))
case("uneven", {"frequencies": F4, "psd": [1.0, 2.0, 3.0, 4.0]},
     "shares 0.1, 0.2, 0.3, 0.4 on unit bins: entropy -sum q ln q")
case("cut_band", {"frequencies": F4, "psd": [1.0, 2.0, 3.0, 4.0], "band": [0.25, 2.75]},
     "band [0.25, 2.75] cuts bins 0 and 3 to a quarter")
case("span_clipped", {"frequencies": F4, "psd": [2.0, 1.0, 1.0, 2.0], "span": [0.0, 3.0]},
     "span (0, 3): halved bins 0 and 3 at density 4, inner bins at 1; power 6")
case("flat_past_doubles", {"frequencies": [k * 2.0**1021 for k in (-3, -1, 1, 3)],
                           "psd": [2.0**-10] * 4},
     "flat on 2^1022 Hz bins from -2^1023 to 2^1023: entropy 1024 ln 2, bandwidth 2^1024, past "
     "the doubles, normalized 1 (ADR 0810)", F(2) ** 1024)
case("flat_subnormal", {"frequencies": [k * 2.0**-1060 for k in range(4)], "psd": [1.0] * 4},
     "flat on 2^-1060 Hz bins: entropy ln(2^-1058), bandwidth 2^-1058, normalized 1; the "
     "unit-power densities, 2^1058, are past the doubles unscaled (ADR 0810)", F(2) ** -1058)
case("flat_near_largest", {"frequencies": [k * 2.0**-10 for k in range(4)], "psd": [2.0**1023] * 4},
     "flat at 2^1023 on 2^-10 Hz bins: entropy ln(2^-8), bandwidth 2^-8, normalized 1; the power "
     "stays a double once the axis is scaled only if the densities are too (ADR 0810)", F(2) ** -8)

TINY = {"frequencies": [0.0, 2.0**-60], "psd": [math.ldexp(1 + 2.0**-30, -1000),
                                                math.ldexp(2 + 2.0**-20, -1000)]}
TINY_TOL = {"abs": 1e-323, "rel": 1e-12}
case("tiny_bins_tiny_psd", TINY, "by hand in exact fractions: two bins 2^-60 Hz wide on a PSD near 2^-1000, whose bin powers are subnormal: the densities and the ratios are not formed from them (ADR 0815); shares a/(a + b) "
     "and b/(a + b) on 2^-60 Hz bins", tol=TINY_TOL)

err("no_power", {"frequencies": F4, "psd": [0.0, 0.0, 1.0, 0.0], "band": [-0.5, 1.5]},
    "the band has no power")
err("band_outside", {"frequencies": F4, "psd": [1.0] * 4, "band": [-1.0, 3.0]},
    "band [-1, 3] leaves the spectrum [-0.5, 3.5]")
err("one_bin", {"frequencies": [0.0], "psd": [1.0]}, "need at least two bins")

doc = {
    "schema": 1,
    "suite": "spectral_entropy",
    "description": "Spectral entropy (conventions: Spectra, Spectral entropy; ADR 0128).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "spectral_entropy.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/spectral_entropy.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
