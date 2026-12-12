"""Writes vectors/cases/spectral_flatness.json from hand-worked closed forms, stdlib only.

Each case is a short PSD whose density-weighted logs come out as small powers of 2, so the
geometric mean is written in closed form (for example 4**(3/4) = 2**1.5) and the arithmetic mean
is a short fraction (conventions: Spectra, Spectral flatness; ADR 0120).

Run from the repo root: python vectors/generators/spectral_flatness.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import decimal
import json
import math
import pathlib
import sys

TOL = {"abs": 1e-12, "rel": 1e-12}
cases = []


def case(cid, args, geo, arith, why, flat=None, db=None, tol=TOL):
    if flat is None:
        flat = geo / arith
    if db is None:
        db = 10 * (math.log10(geo) - math.log10(arith)) if geo > 0 else "-inf"
    cases.append({"id": f"spectral_flatness.{cid}", "op": "spectral_flatness", "args": args,
                  "expected": {"geometric_mean": geo, "arithmetic_mean": arith,
                               "flatness": flat, "flatness_db": db},
                  "tol": tol, "source": why})


def err(cid, args, why):
    cases.append({"id": f"spectral_flatness.{cid}", "op": "spectral_flatness", "args": args,
                  "error": "invalid_argument", "source": why})


F4 = [0.0, 1.0, 2.0, 3.0]
case("flat", {"frequencies": F4, "psd": [2.0, 2.0, 2.0, 2.0]}, 2.0, 2.0,
     "by hand: a constant density 2; both means 2, flatness 1, 0 dB")
case("two_level", {"frequencies": [0.0, 1.0], "psd": [1.0, 4.0]}, 2.0, 2.5,
     "by hand: G = sqrt(1 x 4) = 2, A = 5/2, flatness 0.8")
case("three_level", {"frequencies": [0.0, 1.0, 2.0], "psd": [1.0, 4.0, 16.0]}, 4.0, 7.0,
     "by hand: G = (1 x 4 x 16)^(1/3) = 4, A = 21/3 = 7")
case("cut_bins", {"frequencies": F4, "psd": [1.0, 4.0, 4.0, 1.0], "band": [0.0, 2.0]},
     2 ** 1.5, 3.25,
     "by hand: band [0, 2] overlaps bins 0, 1, 2 by 0.5, 1, 0.5 (W = 2); ln G = (0.5 ln 1 + "
     "1.5 ln 4) / 2, G = 4^(3/4) = 2^1.5; A = (0.5 + 4 + 2) / 2 = 3.25")
case("zero_bin", {"frequencies": [0.0, 1.0, 2.0], "psd": [0.0, 4.0, 4.0]}, 0.0, 8 / 3,
     "by hand: a zero bin inside makes G = 0, flatness 0, -inf dB; A = 8/3")
case("zero_bin_outside_band", {"frequencies": F4, "psd": [0.0, 1.0, 4.0, 0.0],
                               "band": [0.5, 2.5]}, 2.0, 2.5,
     "by hand: band [0.5, 2.5] is exactly bins 1 and 2; the zero bins only touch its edges, "
     "weight 0, so G = sqrt(1 x 4) = 2, A = 5/2")
case("span_clipped", {"frequencies": F4, "psd": [2.0, 1.0, 1.0, 2.0], "span": [0.0, 3.0]},
     4 ** (1 / 3), 2.0,
     "by hand: span (0, 3) halves bins 0 and 3, which keep their power 2, so density 4 over "
     "width 0.5; W = 3, ln G = (0.5 ln 4 + 0.5 ln 4) / 3, G = 4^(1/3); A = (2 + 1 + 1 + 2) / 3 = 2")
LEVEL = math.ldexp(1.7, 900)
case("flat_far_level", {"frequencies": F4, "psd": [LEVEL] * 4}, LEVEL, LEVEL,
     "by hand: a constant density 1.7 x 2^900; both means are the level, flatness 1, 0 dB "
     "(ADR 0703: the logs near 625 once left flatness 4e-14 above 1)",
     tol={"abs": 2e-15, "rel": 1e-15})
case("subnormal_geometric_mean", {"frequencies": [0.0, 1.0], "psd": [5e-324, math.ldexp(3, -1000)]},
     math.sqrt(3) * math.ldexp(1, -1037), (5e-324 + math.ldexp(3, -1000)) / 2,
     "by hand: G = (2^-1074 x 3 x 2^-1000)^(1/2) = 3^0.5 2^-1037, a subnormal with 37 bits; "
     "A = 3 x 2^-1001 to 1 part in 2^75, so flatness = 2^-36 / 3^0.5 and "
     "dB = -360 log10 2 - 5 log10 3, from the closed form, not from the rounded G (ADR 0703); "
     "abs is two subnormal steps",
     flat=math.ldexp(1, -36) / math.sqrt(3), db=-360 * math.log10(2) - 5 * math.log10(3),
     tol={"abs": 1e-323, "rel": 1e-14})
case("geometric_mean_past_exp", {"frequencies": [0.0, 1.0], "psd": [5e-324, math.ldexp(1, 1023)]},
     math.sqrt(2) * math.ldexp(1, -26), math.ldexp(1, 1022),
     "by hand: G = (2^-1074 x 2^1023)^(1/2) = 2^-25.5, A = 2^1022 to 1 part in 2^2096; "
     "ln(G/A) = -1047.5 ln 2, about -726, past exp's range; flatness 2^-1047.5 is subnormal, "
     "dB = -10475 log10 2 (ADR 0703)",
     flat=math.ldexp(math.sqrt(2), -1048), db=-10475 * math.log10(2),
     tol={"abs": 1e-323, "rel": 1e-12})

TINY = {"frequencies": [0.0, 2.0**-60], "psd": [math.ldexp(1 + 2.0**-30, -1000),
                                                math.ldexp(2 + 2.0**-20, -1000)]}
TINY_TOL = {"abs": 1e-323, "rel": 1e-12}
# G = 2^-1000 sqrt((1 + 2^-30)(2 + 2^-20)) to 50 digits; A = (a + b)/2 exactly
_D = decimal.Context(prec=50)
_R = _D.sqrt(_D.multiply(1 + decimal.Decimal(2) ** -30, 2 + decimal.Decimal(2) ** -20))
_ARITH = (1 + 2.0**-30 + 2 + 2.0**-20) / 2  # exact: 34 bits
_FLAT = _D.divide(_R, decimal.Decimal(_ARITH))
case("tiny_bins_tiny_psd", TINY, math.ldexp(float(_R), -1000), math.ldexp(_ARITH, -1000),
     "by hand: " + "two bins 2^-60 Hz wide on a PSD near 2^-1000, whose bin powers are subnormal: the densities and the weights are not formed from them (ADR 0814)" + "; G = 2^-1000 ((1 + 2^-30)(2 + 2^-20))^(1/2) and "
     "A = 2^-1000 (3 + 2^-20 + 2^-30)/2, both to 50 digits",
     flat=float(_FLAT), db=float(10 * _D.log10(_FLAT)), tol=TINY_TOL)

err("band_reversed", {"frequencies": F4, "psd": [1.0] * 4, "band": [2.0, 1.0]},
    "band low must be below band high")
err("band_empty", {"frequencies": F4, "psd": [1.0] * 4, "band": [1.0, 1.0]},
    "band low must be below band high")
err("band_outside", {"frequencies": F4, "psd": [1.0] * 4, "band": [0.0, 4.0]},
    "band [0, 4] leaves the spectrum [-0.5, 3.5]")
err("band_inf", {"frequencies": F4, "psd": [1.0] * 4, "band": [0.0, "inf"]},
    "band edges must be finite")
err("no_power", {"frequencies": F4, "psd": [0.0, 0.0, 0.0, 1.0], "band": [-0.5, 1.5]},
    "the band has no power")
err("negative_psd", {"frequencies": F4, "psd": [1.0, -1.0, 1.0, 1.0]},
    "psd must be non-negative")

doc = {
    "schema": 1,
    "suite": "spectral_flatness",
    "description": "Spectral flatness (conventions: Spectra, Spectral flatness; ADR 0120).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "spectral_flatness.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/spectral_flatness.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
