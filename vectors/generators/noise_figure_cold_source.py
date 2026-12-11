"""Writes vectors/cases/noise_figure_cold_source.json by hand, using only the Python standard library.

Each case is the cold-source formula worked by hand (conventions: Noise figure, Cold source;
ADR 0792): the device's output noise is k*B*G*(T_s + T_e), so T_e = P/(k*B*G) - T_s and
F = 1 + T_e/T0, with T0 = 290 K and k = 1.380649e-23 J/K exact. The arithmetic is done in exact
fractions from the arguments as written; only a gain that is not a whole number of tens of dB
brings a rounded 10^(G/10) in.

Run from the repo root: python vectors/generators/noise_figure_cold_source.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import math
import pathlib
import sys
from fractions import Fraction as F

OP = "noise_figure_cold_source"
T0 = 290
K = F("1.380649e-23")
cases = []


def gain(g_db):
    return F(10) ** int(g_db // 10) if g_db % 10 == 0 else F(10 ** (g_db / 10))


def expected(p, g_db, b, ts):
    te = F(p) / (K * F(b) * gain(g_db)) - F(ts)
    f = 1 + te / T0
    return {"noise_factor": float(f), "noise_figure_db": 10 * math.log10(f),
            "noise_temperature": float(te)}


for cid, args, why in (
    ("te_710", {"output_power": 1.380649e-12, "gain_db": 20.0, "bandwidth": 1e6},
     "by hand: k B G = 1.380649e-23 * 1e6 * 100 = 1.380649e-15 W/K, so P is k B G * 1000 K: "
     "T_e = 1000 - 290 = 710 K, F = 1000/290"),
    ("exactly_t0", {"output_power": 4.0038821e-13, "gain_db": 20.0, "bandwidth": 1e6},
     "by hand: P = k B G T0 to the digits written, so T_e = 0 K up to their rounding, F = 1"),
    ("textbook_3db", {"output_power": 7.989e-12, "gain_db": 30.0, "bandwidth": 1e6},
     "by hand: about -81 dBm out of 30 dB gain over 1 MHz: k B G = 1.380649e-14 W/K, "
     "T_s + T_e = 578.64 K, NF about 3 dB"),
    ("liquid_nitrogen", {"output_power": 1.380649e-17, "gain_db": 10.0, "bandwidth": 1e5,
                         "source_temperature": 77.0},
     "by hand: k B G = 1.380649e-17 W/K, so T_s + T_e = 1 K, below T_s: T_e = 1 - 77 = -76 K, "
     "F = 1 - 76/290"),
    ("cold_load_0k", {"output_power": 2.761298e-16, "gain_db": 0.0, "bandwidth": 2e5,
                      "source_temperature": 0.0},
     "by hand: k B = 2.761298e-18 W/K, P/(kB) = 100 K = T_e with a 0 K source, F = 39/29"),
    ("loss_3db", {"output_power": 1e-16, "gain_db": -3.0, "bandwidth": 1e4,
                  "source_temperature": 300.0},
     "by hand: G = 10^-0.3, T_e = 1e-16/(k 1e4 G) - 300"),
    ("high_gain", {"output_power": 1e-6, "gain_db": 60.0, "bandwidth": 2.5e7},
     "by hand: G = 1e6, k B G = 3.4516225e-10 W/K, T_e = 1e-6/3.4516225e-10 - 290"),
    ("kb_subnormal", {"output_power": 1.380649e-21, "gain_db": 3000.0, "bandwidth": 1e-300},
     "by hand: k B = 1.4e-323 is subnormal, G = 1e300, P/(k B G) about 100 K, T_e about -190 K "
     "(ADR 0801)"),
    ("gain_past_the_doubles", {"output_power": 1.380649e269, "gain_db": 3200.0,
                               "bandwidth": 1e-30},
     "by hand: G = 1e320 is past the doubles, k B G = 1.4e267, T_e about 100 - 290 K (ADR 0801)"),
    ("gain_below_the_doubles", {"output_power": 1.380649e-51, "gain_db": -3300.0,
                                "bandwidth": 1e300},
     "by hand: G = 1e-330 is below the doubles, k B G = 1.4e-53, T_e about 100 - 290 K "
     "(ADR 0801)"),
    ("gain_past_every_double", {"output_power": 1e-12, "gain_db": 4000.0, "bandwidth": 1e6,
                                "source_temperature": 0.0},
     "by hand: P/(k B G) = 7e-396 is 0 in doubles, so with a 0 K source T_e = 0, F = 1 "
     "(ADR 0801)"),
):
    cases.append({"id": f"{OP}.{cid}", "op": OP, "args": args,
                  "expected": expected(args["output_power"], args["gain_db"], args["bandwidth"],
                                       args.get("source_temperature", T0)),
                  "tol": {"abs": 1e-12, "rel": 1e-12}, "source": why})
base = {"output_power": 1e-12, "gain_db": 20.0, "bandwidth": 1e6}
for cid, change, why in (
    ("power_zero", {"output_power": 0.0}, "output_power must be positive"),
    ("power_negative", {"output_power": -1e-12}, "output_power must be positive"),
    ("power_inf", {"output_power": "inf"}, "output_power must be finite"),
    ("power_nan", {"output_power": "nan"}, "output_power must be finite"),
    ("gain_inf", {"gain_db": "inf"}, "gain_db must be finite"),
    ("gain_nan", {"gain_db": "nan"}, "gain_db must be finite"),
    ("gain_overflows", {"gain_db": 4000.0}, "P/(k B G) = 7e-396 is 0 in doubles, so F = 1 - 290/290 = 0 is not positive"),
    ("gain_underflows", {"gain_db": -4000.0}, "P/(k B G) = 7e404 is past the doubles, so F is not finite"),
    ("quotient_overflows_cold", {"gain_db": -4000.0, "source_temperature": 0.0},
     "P/(k B G) = 7e404 is past the doubles, so F is not finite even with a 0 K source"),
    ("kbg_overflows", {"gain_db": 3000.0, "bandwidth": 1e300}, "k B G = 1.4e577, P/(k B G) = 7e-590 is 0 in doubles, so F = 0 is not positive"),
    ("bandwidth_zero", {"bandwidth": 0.0}, "bandwidth must be positive"),
    ("bandwidth_negative", {"bandwidth": -1e6}, "bandwidth must be positive"),
    ("bandwidth_inf", {"bandwidth": "inf"}, "bandwidth must be finite"),
    ("source_negative", {"source_temperature": -1.0}, "source_temperature must not be negative"),
    ("source_nan", {"source_temperature": "nan"}, "source_temperature must be finite"),
    ("source_inf", {"source_temperature": "inf"}, "source_temperature must be finite"),
    ("negative_noise_factor", {"output_power": 4.0038821e-13, "source_temperature": 1000.0},
     "by hand: P = k B G * 290 K, T_s = 1000 K: T_e = -710 K, F = 1 - 710/290 < 0"),
):
    cases.append({"id": f"{OP}.{cid}", "op": OP, "args": base | change,
                  "error": "invalid_argument", "source": why})

doc = {
    "schema": 1,
    "suite": "noise_figure_cold_source",
    "description": "Noise figure by the cold-source method (conventions: Noise figure, Cold source; "
                   "ADR 0792).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "noise_figure_cold_source.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/noise_figure_cold_source.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
