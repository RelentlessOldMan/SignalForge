"""Writes vectors/cases/noise_figure_spectrum.json by hand, using only the Python standard library.

Each case is the Y-factor noise figure worked bin by bin (conventions: Noise figure, Spectrum;
ADR 0794), in exact fractions from the arguments as written: T_h = T0*(1 + ENR), Y = hot/cold, the
noise temperature by its definition T_e = (T_h - Y*T_c)/(Y - 1) and F = 1 + T_e/T0, T0 = 290 K.
That is the definition of the noise temperature, not the noise-factor form the code uses. Only an
ENR that is not a whole number of tens of dB brings a rounded 10^(ENR/10) in.

Run from the repo root: python vectors/generators/noise_figure_spectrum.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import math
import pathlib
import sys
from fractions import Fraction as F

OP = "noise_figure_y_factor_spectrum"
T0 = 290
cases = []


def enr(enr_db):
    return F(10) ** int(enr_db // 10) if enr_db % 10 == 0 else F(10 ** (enr_db / 10))


def expected(a):
    tc = F(a.get("cold_temperature", T0))
    n = len(a["hot_psd"])
    e = a["enr_db"] if isinstance(a["enr_db"], list) else [a["enr_db"]] * n
    out = {"y_factor": [], "noise_factor": [], "noise_figure_db": [], "noise_temperature": []}
    for hot, cold, enr_db in zip(a["hot_psd"], a["cold_psd"], e):
        y = F(hot) / F(cold)
        te = (T0 * (1 + enr(enr_db)) - y * tc) / (y - 1)
        f = 1 + te / T0
        out["y_factor"].append(float(y))
        out["noise_factor"].append(float(f))
        out["noise_figure_db"].append(10 * math.log10(f))
        out["noise_temperature"].append(float(te))
    return out


def args(hot, cold, enr_db, tc=None):
    a = {"hot_psd": hot, "cold_psd": cold, "enr_db": enr_db}
    return a if tc is None else a | {"cold_temperature": tc}


for cid, a, why in (
    ("one_bin", args([30.0], [10.0], 10.0),
     "by hand: ENR 10, T_h = 3190 K, Y = 3: T_e = (3190 - 870)/2 = 1160 K, F = 5"),
    ("rising_noise", args([11.0, 9.0, 5.0, 3.0], [1.0, 1.0, 1.0, 1.0], 10.0),
     "by hand: ENR 10, Y = 11, 9, 5, 3: T_e = (3190 - 290 Y)/(Y - 1) = 0, 72.5, 435, 1160 K; "
     "F = 1, 1.25, 2.5, 5"),
    ("enr_per_bin", args([11.0, 101.0, 2.0], [1.0, 1.0, 1.0], [10.0, 20.0, 0.0]),
     "by hand: ENR 10, 100, 1 (an ENR table read at the bins), Y = 11, 101, 2: T_e = 0, 0, (580 - 580)/1 = 0 K"),
    ("cold_77k", args([20.0, 8.0], [2.0, 2.0], [15.0, 15.5], 77.0),
     "by hand: T_c = 77 K, ENR 10^1.5 and 10^1.55: T_e = (T_h - 77 Y)/(Y - 1) for Y = 10 and 4"),
    ("gain_shape", args([3e-12, 6e-13, 9e-14], [1e-12, 2e-13, 3e-14], 10.0),
     "by hand: Y = 3 in every bin (to the decimals' rounding), whatever each bin's gain: "
     "T_e = 1160 K, F = 5 in each"),
    ("below_one", args([12.0, 3.0], [1.0, 1.0], [0.0, 10.0]),
     "by hand: ENR 1, Y = 12: T_e = (580 - 3480)/11 = -2900/11 K, F = 1/11, returned as it is; "
     "bin 1 Y = 3: F = 5"),
):
    cases.append({"id": f"{OP}.{cid}", "op": OP, "args": a, "expected": expected(a),
                  "tol": {"abs": 1e-12, "rel": 1e-12}, "source": why})
base = args([30.0, 9.0], [10.0, 1.0], 10.0)
for cid, change, why in (
    ("empty", {"hot_psd": [], "cold_psd": []}, "hot_psd must not be empty"),
    ("lengths_differ", {"cold_psd": [10.0]}, "cold_psd must be as long as hot_psd"),
    ("enr_length", {"enr_db": [10.0, 10.0, 10.0]}, "enr_db must be one value or one per bin"),
    ("hot_not_above_cold", {"hot_psd": [30.0, 1.0]}, "bin 1: hot must be above cold"),
    ("cold_zero", {"cold_psd": [0.0, 1.0]}, "bin 0: cold must be positive"),
    ("hot_inf", {"hot_psd": [30.0, "inf"]}, "bin 1: hot must be finite"),
    ("enr_nan", {"enr_db": [10.0, "nan"]}, "bin 1: enr_db must be finite"),
    ("enr_overflows", {"enr_db": [4000.0, 10.0]}, "bin 0: ENR = 10^400 overflows"),
    ("enr_minus_inf", {"enr_db": [10.0, "-inf"], "cold_temperature": 77.0},
     "bin 1: enr_db must be finite; -inf would make ENR 0 and F = 9 (1 - 77/290)/8 finite and "
     "positive (ADR 0890)"),
    ("cold_temperature_zero", {"cold_temperature": 0.0}, "cold_temperature must be positive"),
    ("f_negative", {"hot_psd": [30.0, 2.0], "cold_psd": [10.0, 1.0], "enr_db": [10.0, 0.0],
                    "cold_temperature": 580.0},
     "by hand: bin 1 ENR 1, Y = 2, T_c = 2 T0: F = (1 - 2)/1 = -1"),
):
    cases.append({"id": f"{OP}.{cid}", "op": OP, "args": base | change,
                  "error": "invalid_argument", "source": why})

doc = {
    "schema": 1,
    "suite": "noise_figure_spectrum",
    "description": "The Y-factor noise figure in every bin of two spectra (conventions: Noise "
                   "figure, Spectrum; ADR 0794).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "noise_figure_spectrum.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/noise_figure_spectrum.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
