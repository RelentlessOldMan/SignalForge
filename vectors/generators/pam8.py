"""Writes vectors/cases/pam8.json, stdlib only.

Gray 8-PAM mapping, hard decisions and max-log LLRs (conventions: Bits and symbols, Soft
demapping; ADR 0779). The levels are (1 - 2a)(4 + (1 - 2b)(3 - 2c)) over sqrt 21; the map's
expected values are those quotients correctly rounded, from 60-digit decimal. The hard decisions
are by hand against 2, 4 and 6 over sqrt 21. The LLRs are the definition, min over bit 1 of
(x - l)^2 minus min over bit 0, in units of 1/sqrt 21 with x = Re(y) sqrt 21, taken in 60-digit
decimal against the exact levels (not the rounded ones the libraries hold) and rounded once; Q
adds the same |Im y|^2 to every distance and drops out.

Run from the repo root: python vectors/generators/pam8.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import math
import pathlib
import sys
from decimal import Decimal, getcontext

getcontext().prec = 60
R21 = Decimal(21).sqrt()
# the Gray table, by hand: 000 001 011 010 110 111 101 100 from the top level down
LEVEL = {(0, 0, 0): 7, (0, 0, 1): 5, (0, 1, 1): 3, (0, 1, 0): 1,
         (1, 1, 0): -1, (1, 1, 1): -3, (1, 0, 1): -5, (1, 0, 0): -7}
assert all((1 - 2 * a) * (4 + (1 - 2 * b) * (3 - 2 * c)) == v for (a, b, c), v in LEVEL.items())
cases = []


def add(cid, op, args, expected, why, tol=None):
    case = {"id": f"{op}.{cid}", "op": op, "args": args, "expected": expected, "source": why}
    if tol is not None:
        case["tol"] = tol
    cases.append(case)


def err(cid, op, why, args):
    cases.append({"id": f"{op}.{cid}", "op": op, "args": args, "error": "invalid_argument",
                  "source": why})


def enc_c(zs):
    return {"re": [z[0] for z in zs], "im": [z[1] for z in zs]}


def pam8(bits):
    out = []
    for n in range(0, len(bits), 3):
        out.append((float(LEVEL[tuple(bits[n:n + 3])] / R21), 0.0))
    return enc_c(out)


def llr(zs, n0):
    out = []
    for re, _ in zs:
        x = Decimal(re) * R21
        d = {k: (x - v) ** 2 for k, v in LEVEL.items()}
        for i in range(3):
            one = min(v for k, v in d.items() if k[i] == 1)
            zero = min(v for k, v in d.items() if k[i] == 0)
            out.append(float((one - zero) / 21 / Decimal(n0)))
    return out


# the thresholds as the convention takes them: the quotients in double precision
T2, T4, T6 = (k / 21.0 ** 0.5 for k in (2, 4, 6))
assert (T2, T4, T6) == tuple(float(k / R21) for k in (2, 4, 6))
assert abs(T4 - 0.872871560943969) < 1e-15  # 4/sqrt 21 = 0.87287156094396952..., by hand

# mapping
ALL = [b for k in LEVEL for b in k]
add("levels", "pam8_map", {"bits": ALL}, pam8(ALL),
    "000, 001, 011, 010, 110, 111, 101, 100 to 7, 5, 3, 1, -1, -3, -5, -7 over sqrt 21, "
    "correctly rounded from 60-digit decimal")
assert abs(pam8(ALL)["re"][0] - 1.527525232) < 1e-9  # 7/sqrt 21 = sqrt(7/3) = 1.5275252316..., by hand
add("empty", "pam8_map", {"bits": []}, {"re": [], "im": []}, "no bits, no symbols")
SEQ = [1, 0, 1, 0, 1, 0, 0, 0, 1, 1, 1, 1, 0, 0, 0]
add("sequence", "pam8_map", {"bits": SEQ}, pam8(SEQ), "triples taken MSB first, in order")
err("not_triple", "pam8_map", "8-PAM needs a multiple of 3 bits", {"bits": [0, 1, 1, 0]})
err("bit_2", "pam8_map", "bits must be 0 or 1", {"bits": [0, 0, 2]})
err("bit_2_first", "pam8_map", "bits must be 0 or 1", {"bits": [2, 0, 0]})

# hard decisions
add("levels", "pam8_demap_hard", {"symbols": pam8(ALL)}, ALL, "each level decides its own triple")
H = [(0.9, -5.0), (-0.1, 0.7), (0.0, 0.0), (-0.0, 1.0), (-2.0, -0.5), (T2, 0.0), (-T4, 0.0),
     (T6, 0.0), (math.nextafter(T6, 0), 3.0), (math.nextafter(T2, 1), 0.0), (-1e-300, 0.0),
     (1e300, 0.0)]
add("noisy_and_ties", "pam8_demap_hard", {"symbols": enc_c(H)},
    [0, 0, 1, 1, 1, 0, 0, 1, 0, 0, 1, 0, 1, 0, 0, 0, 1, 0, 1, 0, 1, 0, 0, 0, 0, 0, 1, 0, 1, 1,
     1, 1, 0, 0, 0, 0],
    "by hand: thresholds 0 and 2, 4, 6 over sqrt 21 = 0.436..., 0.873..., 1.309...; 0 of either "
    "sign decides 010; on a threshold each bit is 1 only strictly inside its regions, so 2/sqrt 21 "
    "decides 010, 4/sqrt 21 decides 001 and 6/sqrt 21 decides 000; Q is ignored")
add("empty", "pam8_demap_hard", {"symbols": {"re": [], "im": []}}, [], "no symbols, no bits")
err("nan", "pam8_demap_hard", "a NaN symbol has no nearest level",
    {"symbols": {"re": [1.0, "nan"], "im": [0.0, 0.0]}})
err("nan_q", "pam8_demap_hard", "a NaN in Q is refused though Q is ignored",
    {"symbols": {"re": [1.0], "im": ["nan"]}})

# LLRs
TOL = {"abs": 1e-13, "rel": 1e-13}
by_hand = [(6.5 / 21.0 ** 0.5, -0.2)]
add("by_hand", "pam8_demap_llr", {"symbols": enc_c(by_hand), "noise_variance": 0.25},
    llr(by_hand, 0.25), "by hand, in units of 1/sqrt 21: x = 6.5 is 0.5 from 7, 7.5 from -1 "
    "(b0: (56.25 - 0.25)/21/0.25 = 10.667), 3.5 from 3 (b1: (12.25 - 0.25)/5.25 = 2.2857) and "
    "1.5 from 5 (b2: (2.25 - 0.25)/5.25 = 0.38095)", TOL)
assert [round(v, 9) for v in llr(by_hand, 0.25)] == [10.666666667, 2.285714286, 0.380952381]
L = [(-1.7, 0.0), (0.2, -0.4), (-0.3, 9.0), (0.0, 0.0), (1.9, 0.0), (-0.95, 0.0), (5.0, 0.0),
     (0.6, 0.0), (-1.2, 0.0)]
add("spread", "pam8_demap_llr", {"symbols": enc_c(L), "noise_variance": 0.1}, llr(L, 0.1),
    "outer, inner, between and beyond the levels, against the exact levels in 60-digit decimal",
    TOL)
add("levels", "pam8_demap_llr", {"symbols": pam8(ALL), "noise_variance": 2.0},
    llr(list(zip(pam8(ALL)["re"], pam8(ALL)["im"])), 2.0),
    "each level: its own triple's signs, magnitudes from the exact levels", TOL)
add("empty", "pam8_demap_llr", {"symbols": {"re": [], "im": []}, "noise_variance": 1.0}, [],
    "no symbols, no LLRs")
err("n0_zero", "pam8_demap_llr", "noise variance must be positive",
    {"symbols": [1.0], "noise_variance": 0.0})
err("n0_nan", "pam8_demap_llr", "noise variance must be finite",
    {"symbols": [1.0], "noise_variance": "nan"})
err("inf_symbol", "pam8_demap_llr", "symbols must be finite",
    {"symbols": {"re": ["inf"], "im": [0.0]}, "noise_variance": 1.0})

doc = {
    "schema": 1,
    "suite": "pam8",
    "description": "Gray 8-PAM mapping, hard decisions and max-log LLRs (conventions: Bits and "
                   "symbols, Soft demapping; ADR 0779).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "pam8.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/pam8.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
