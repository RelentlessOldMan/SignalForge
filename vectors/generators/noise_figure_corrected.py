"""Writes vectors/cases/noise_figure_corrected.json by hand, using only the Python standard library.

Each case is the second-stage correction worked by hand (conventions: Noise figure, Second-stage
correction; ADR 0793), in exact fractions from the arguments as written: T_h = T0*(1 + ENR); each
power pair's noise temperature by its definition T_e = (T_h - Y*T_c)/(Y - 1); the device's gain
G1 = (hot - cold)/(receiver_hot - receiver_cold); T1 = T12 - T2/G1 and F = 1 + T1/T0, T0 = 290 K.
That is the definition of the noise temperatures, not the noise-factor form the code uses. Only an
ENR that is not a whole number of tens of dB brings a rounded 10^(ENR/10) in.

Run from the repo root: python vectors/generators/noise_figure_corrected.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import math
import pathlib
import sys
from fractions import Fraction as F

OP = "noise_figure_y_factor_corrected"
T0 = 290
cases = []


def enr(enr_db):
    return F(10) ** int(enr_db // 10) if enr_db % 10 == 0 else F(10 ** (enr_db / 10))


def expected(a):
    tc = F(a.get("cold_temperature", T0))
    th = T0 * (1 + enr(a["enr_db"]))

    def te(hot, cold):
        y = F(hot) / F(cold)
        return (th - y * tc) / (y - 1)

    t12 = te(a["hot_power"], a["cold_power"])
    t2 = te(a["receiver_hot_power"], a["receiver_cold_power"])
    g = (F(a["hot_power"]) - F(a["cold_power"])) / (
        F(a["receiver_hot_power"]) - F(a["receiver_cold_power"]))
    t1 = t12 - t2 / g
    f = 1 + t1 / T0
    return {"noise_factor": float(f), "noise_figure_db": 10 * math.log10(f),
            "noise_temperature": float(t1), "gain_db": 10 * math.log10(g),
            "system_noise_factor": float(1 + t12 / T0),
            "receiver_noise_factor": float(1 + t2 / T0)}


def args(h, c, rh, rc, enr_db, tc=None):
    a = {"hot_power": h, "cold_power": c, "receiver_hot_power": rh, "receiver_cold_power": rc,
         "enr_db": enr_db}
    return a if tc is None else a | {"cold_temperature": tc}


for cid, a, why in (
    ("gain_10_enr_10", args(30.0, 10.0, 3.0, 1.0, 10.0),
     "by hand: ENR 10, T_h = 3190 K. Y12 = 3: T12 = (3190 - 870)/2 = 1160 K. Y2 = 3: T2 = 1160 K. "
     "G1 = 20/2 = 10: T1 = 1160 - 116 = 1044 K, F = 1 + 1044/290 = 4.6"),
    ("gain_1", args(6.0, 2.0, 6.0, 2.0, 10.0),
     "by hand: the device a perfect wire (G1 = 1) and both readings equal: T1 = T12 - T2 = 0, F = 1"),
    ("gain_100", args(400.0, 100.0, 4.0, 1.0, 10.0),
     "by hand: Y12 = Y2 = 4: T12 = T2 = (3190 - 1160)/3 = 2030/3 K, G1 = 300/3 = 100: "
     "T1 = (2030/3)*0.99 = 669.9 K, F = 1 + 669.9/290 = 3.31"),
    ("cold_77k", args(50.0, 20.0, 4.0, 1.0, 15.0, 77.0),
     "by hand: ENR 10^1.5, T_c = 77 K; T_e = (T_h - Y*77)/(Y - 1) for Y12 = 2.5 and Y2 = 4, G1 = 10"),
    ("loss", args(1.8, 1.0, 9.0, 1.0, 10.0),
     "by hand: Y12 = 1.8: T12 = (3190 - 522)/0.8 = 3335 K; Y2 = 9: T2 = (3190 - 2610)/8 = 72.5 K; "
     "G1 = 0.8/8 = 0.1 (a 10 dB loss): T1 = 3335 - 725 = 2610 K, F = 10"),
    ("gain_0_2", args(2.6, 1.0, 9.0, 1.0, 10.0),
     "by hand: Y12 = 2.6: T12 = (3190 - 754)/1.6 = 1522.5 K; Y2 = 9: T2 = 72.5 K; G1 = 0.2: "
     "T1 = 1522.5 - 362.5 = 1160 K, F = 5"),
    ("cold_300k", args(5.0, 1.0, 9.0, 1.0, 10.0, 300.0),
     "by hand: T_c = 300 K: Y12 = 5: T12 = (3190 - 1500)/4 = 422.5 K; Y2 = 9: T2 = (3190 - 2700)/8 "
     "= 61.25 K; G1 = 4/8 = 0.5: T1 = 422.5 - 122.5 = 300 K, F = 59/29"),
    ("gain_0_25", args(3.0, 1.0, 9.0, 1.0, 10.0),
     "by hand: Y12 = 3: T12 = 1160 K; Y2 = 9: T2 = 72.5 K; G1 = 2/8 = 0.25: T1 = 1160 - 290 = 870 K, "
     "F = 4"),
    ("below_one", args(9.0, 1.0, 3.0, 1.0, 10.0),
     "by hand: Y12 = 9: T12 = 72.5 K; Y2 = 3: T2 = 1160 K; G1 = 8/2 = 4: T1 = 72.5 - 290 = -217.5 K, "
     "F = 0.25, returned as it is"),
):
    cases.append({"id": f"{OP}.{cid}", "op": OP, "args": a, "expected": expected(a),
                  "tol": {"abs": 1e-12, "rel": 1e-12}, "source": why})
base = args(30.0, 10.0, 3.0, 1.0, 10.0)
for cid, change, why in (
    ("hot_not_above_cold", {"hot_power": 10.0}, "hot_power must be above cold_power"),
    ("cold_zero", {"cold_power": 0.0}, "cold_power must be positive"),
    ("hot_inf", {"hot_power": "inf"}, "hot_power must be finite"),
    ("receiver_hot_not_above", {"receiver_hot_power": 1.0}, "receiver_hot_power must be above "
     "receiver_cold_power"),
    ("receiver_cold_zero", {"receiver_cold_power": 0.0}, "receiver_cold_power must be positive"),
    ("receiver_hot_nan", {"receiver_hot_power": "nan"}, "receiver_hot_power must be finite"),
    ("enr_inf", {"enr_db": "inf"}, "enr_db must be finite"),
    ("enr_overflows", {"enr_db": 4000.0}, "ENR = 10^400 overflows"),
    ("cold_temperature_zero", {"cold_temperature": 0.0}, "cold_temperature must be positive"),
    ("system_f_negative", {"hot_power": 2.0, "cold_power": 1.0, "receiver_hot_power": 3.0,
                           "enr_db": 0.0, "cold_temperature": 580.0},
     "by hand: ENR 1, Y12 = 2, T_c = 2 T0: the chain's F = (1 - 2)/1 = -1"),
    ("receiver_f_negative", {"hot_power": 3.0, "cold_power": 1.0, "receiver_hot_power": 20.0,
                             "enr_db": 10.0, "cold_temperature": 580.0},
     "by hand: ENR 10, T_c = 2 T0: Y12 = 3 gives F12 = (10 - 3)/2 = 3.5, but Y2 = 20 gives the "
     "receiver's F = (10 - 20)/19 < 0"),
    ("y_overflows", {"hot_power": 1e300, "cold_power": 1e-300, "receiver_hot_power": 2e-300,
                     "receiver_cold_power": 1e-300, "enr_db": 15.0},
     "Y12 = 1e600 overflows, so the chain's F is not finite"),
    ("gain_overflows", {"hot_power": 1e300, "cold_power": 1e299, "receiver_hot_power": 2e-300,
                        "receiver_cold_power": 1e-300, "enr_db": 15.0},
     "Y12 = 10 and Y2 = 2 are finite, but G1 = 9e299/1e-300 overflows"),
    ("device_f_negative", {"hot_power": 1.5, "cold_power": 0.5, "receiver_hot_power": 2.0},
     "by hand: ENR 10: F12 = 10/2 = 5, F2 = 10/1 = 10, G1 = 1: F1 = 5 - 9 = -4"),
    ("device_f_zero", {"hot_power": 48.0, "cold_power": 8.0, "receiver_hot_power": 96.0,
                       "receiver_cold_power": 16.0},
     "by hand: ENR 10: F12 = 10/5 = 2, F2 = 10/5 = 2, G1 = 40/80 = 1/2: F1 = 2 - 1/(1/2) = 0"),
):
    cases.append({"id": f"{OP}.{cid}", "op": OP, "args": base | change,
                  "error": "invalid_argument", "source": why})

doc = {
    "schema": 1,
    "suite": "noise_figure_corrected",
    "description": "Second-stage correction of the Y-factor noise figure (conventions: Noise "
                   "figure, Second-stage correction; ADR 0793).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "noise_figure_corrected.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/noise_figure_corrected.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
