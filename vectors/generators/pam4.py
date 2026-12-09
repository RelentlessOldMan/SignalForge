"""Writes vectors/cases/pam4.json, stdlib only.

Gray 4-PAM mapping, hard decisions and max-log LLRs (conventions: Bits and symbols, Soft
demapping; ADR 0775). The levels are (1 - 2 b0)(3 - 2 b1) over sqrt 5; the map's expected values
are those quotients correctly rounded, from 60-digit decimal. The hard decisions are by hand
against 0 and 2/sqrt 5. The LLRs are the definition, min over bit 1 of (x - l)^2 minus min over
bit 0, in units of 1/sqrt 5 with x = Re(y) sqrt 5, taken in 60-digit decimal against the exact
levels (not the rounded ones the libraries hold) and rounded once; Q adds the same |Im y|^2 to
every distance and drops out.

Run from the repo root: python vectors/generators/pam4.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import math
import pathlib
import sys
from decimal import Decimal, getcontext

getcontext().prec = 60
R5 = Decimal(5).sqrt()
LEVEL = {(0, 0): 3, (0, 1): 1, (1, 1): -1, (1, 0): -3}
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


def pam4(bits):
    out = []
    for n in range(0, len(bits), 2):
        out.append((float(LEVEL[(bits[n], bits[n + 1])] / R5), 0.0))
    return enc_c(out)


def llr(zs, n0):
    out = []
    for re, _ in zs:
        x = Decimal(re) * R5
        d = {k: (x - v) ** 2 for k, v in LEVEL.items()}
        for i in range(2):
            one = min(v for k, v in d.items() if k[i] == 1)
            zero = min(v for k, v in d.items() if k[i] == 0)
            out.append(float((one - zero) / 5 / Decimal(n0)))
    return out


T = 2.0 / 5.0 ** 0.5  # the threshold as the convention takes it: the quotient in double precision
assert T == float(2 / R5)
assert 0.8944271909999157 == math.nextafter(T, 0)

# mapping
ALL = [0, 0, 0, 1, 1, 1, 1, 0]
add("levels", "pam4_map", {"bits": ALL}, pam4(ALL),
    "00, 01, 11, 10 to 3, 1, -1, -3 over sqrt 5, correctly rounded from 60-digit decimal")
assert pam4(ALL)["re"] == [1.3416407864998738, 0.4472135954999579, -0.4472135954999579,
                           -1.3416407864998738]  # 3/sqrt 5 = 1.34164078649987381784..., by hand
add("empty", "pam4_map", {"bits": []}, {"re": [], "im": []}, "no bits, no symbols")
SEQ = [1, 0, 1, 0, 0, 1, 1, 1, 0, 0, 0, 1]
add("sequence", "pam4_map", {"bits": SEQ}, pam4(SEQ), "pairs taken MSB first, in order")
err("odd", "pam4_map", "4-PAM needs a multiple of 2 bits", {"bits": [0, 1, 1]})
err("bit_2", "pam4_map", "bits must be 0 or 1", {"bits": [0, 2]})
err("bit_2_first", "pam4_map", "bits must be 0 or 1", {"bits": [2, 0]})

# hard decisions
add("levels", "pam4_demap_hard", {"symbols": pam4(ALL)}, ALL, "each level decides its own pair")
H = [(0.9, -5.0), (-0.1, 0.7), (0.0, 0.0), (-0.0, 1.0), (-2.0, -0.5), (T, 0.0), (-T, 0.0),
     (0.8944271909999157, 3.0), (-1e-300, 0.0), (1e300, 0.0)]
add("noisy_and_ties", "pam4_demap_hard", {"symbols": enc_c(H)},
    [0, 0, 1, 1, 0, 1, 0, 1, 1, 0, 0, 0, 1, 0, 0, 1, 1, 1, 0, 0],
    "by hand: thresholds 0 and 2/sqrt 5 = 0.894...; 0 of either sign decides 01, exactly the "
    "threshold decides the outer level and one ulp below it the inner; Q is ignored")
add("empty", "pam4_demap_hard", {"symbols": {"re": [], "im": []}}, [], "no symbols, no bits")
err("nan", "pam4_demap_hard", "a NaN symbol has no nearest level",
    {"symbols": {"re": [1.0, "nan"], "im": [0.0, 0.0]}})
err("nan_q", "pam4_demap_hard", "a NaN in Q is refused though Q is ignored",
    {"symbols": {"re": [1.0], "im": ["nan"]}})

# LLRs
TOL = {"abs": 1e-13, "rel": 1e-13}
by_hand = [(2.5 / 5.0 ** 0.5, 0.3)]
add("by_hand", "pam4_demap_llr", {"symbols": enc_c(by_hand), "noise_variance": 0.25},
    llr(by_hand, 0.25), "by hand, in units of 1/sqrt 5: x = 2.5 is 0.5 from 3 and 3.5 from -1 "
    "(b0: (12.25 - 0.25)/5/0.25 = 9.6), 1.5 from 1 (b1: (2.25 - 0.25)/5/0.25 = 1.6)", TOL)
assert [round(v, 9) for v in llr(by_hand, 0.25)] == [9.6, 1.6]
L = [(-1.7, 0.0), (0.2, -0.4), (-0.3, 9.0), (0.0, 0.0), (1.9, 0.0), (-0.95, 0.0), (5.0, 0.0)]
add("spread", "pam4_demap_llr", {"symbols": enc_c(L), "noise_variance": 0.1}, llr(L, 0.1),
    "outer, inner, between and beyond the levels, against the exact levels in 60-digit decimal",
    TOL)
add("levels", "pam4_demap_llr", {"symbols": pam4(ALL), "noise_variance": 2.0},
    llr(list(zip(pam4(ALL)["re"], pam4(ALL)["im"])), 2.0),
    "each level: its own pair's signs, magnitudes from the exact levels", TOL)
add("empty", "pam4_demap_llr", {"symbols": {"re": [], "im": []}, "noise_variance": 1.0}, [],
    "no symbols, no LLRs")
err("n0_zero", "pam4_demap_llr", "noise variance must be positive",
    {"symbols": [1.0], "noise_variance": 0.0})
err("n0_nan", "pam4_demap_llr", "noise variance must be finite",
    {"symbols": [1.0], "noise_variance": "nan"})
err("inf_symbol", "pam4_demap_llr", "symbols must be finite",
    {"symbols": {"re": ["inf"], "im": [0.0]}, "noise_variance": 1.0})

doc = {
    "schema": 1,
    "suite": "pam4",
    "description": "Gray 4-PAM mapping, hard decisions and max-log LLRs (conventions: Bits and "
                   "symbols, Soft demapping; ADR 0775).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "pam4.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/pam4.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
