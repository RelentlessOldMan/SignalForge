"""Writes vectors/cases/bpsk.json, stdlib only.

BPSK mapping, hard decisions and max-log LLRs (conventions: Bits and symbols, Soft demapping;
ADR 0769). The expected values come from the definitions: 1 - 2b for the map, the sign of I for
the hard decision, and |y + 1|^2 - |y - 1|^2 over N0 for the LLR, taken in exact rational
arithmetic (fractions) and rounded once; that difference is 4 Re(y) exactly, which the hand
checks below confirm.

Run from the repo root: python vectors/generators/bpsk.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import pathlib
import sys
from fractions import Fraction

TOL = {"abs": 0.0, "rel": 1e-15}
BIG = 1.7976931348623157e308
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


def llr(zs, n0):
    # (min over bit 1 of |y - s|^2 - min over bit 0) / N0, the points +1 (bit 0) and -1 (bit 1)
    out = []
    for a, b in zs:
        re, im = Fraction(a), Fraction(b)
        d1 = (re + 1) ** 2 + im**2
        d0 = (re - 1) ** 2 + im**2
        q = (d1 - d0) / Fraction(n0)
        out.append(float(q) if abs(q) <= Fraction(BIG) else (float("inf") if q > 0 else
                                                              float("-inf")))
    return out


# the map
add("all_labels", "bpsk_map", {"bits": [0, 1]}, {"re": [1.0, -1.0], "im": [0.0, 0.0]},
    "0 -> +1, 1 -> -1 by hand")
add("stream", "bpsk_map", {"bits": [1, 1, 0, 1, 0, 0]},
    {"re": [-1.0, -1.0, 1.0, -1.0, 1.0, 1.0], "im": [0.0] * 6}, "1 - 2b per bit by hand")
add("empty", "bpsk_map", {"bits": []}, {"re": [], "im": []}, "no bits, no symbols")
err("bit_2", "bpsk_map", "bits must be 0 or 1", {"bits": [0, 2]})

# hard decisions
add("signs", "bpsk_demap_hard",
    {"symbols": enc_c([(0.7, -3.0), (-0.2, 5.0), (1e-300, -1.0), (-5e-324, 0.0)])},
    [0, 1, 0, 1], "the sign of I alone, Q ignored, by hand")
add("zeros", "bpsk_demap_hard", {"symbols": enc_c([(0.0, -1.0), (-0.0, 1.0)])}, [0, 0],
    "I of exactly 0, either sign, decides bit 0")
add("infinities", "bpsk_demap_hard",
    {"symbols": {"re": ["inf", "-inf"], "im": [0.0, "inf"]}}, [0, 1],
    "infinite parts decide by sign; only NaN is refused")
add("empty", "bpsk_demap_hard", {"symbols": []}, [], "no symbols, no bits")
add("round_trip", "bpsk_demap_hard", {"symbols": enc_c([(1.0, 0.0), (-1.0, 0.0), (-1.0, 0.0)])},
    [0, 1, 1], "the map's own symbols for 0, 1, 1")
err("nan_real", "bpsk_demap_hard", "a NaN symbol is refused", {"symbols": [1.0, "nan"]})
err("nan_imag", "bpsk_demap_hard", "a NaN in Q is refused too, although Q is ignored",
    {"symbols": {"re": [1.0], "im": ["nan"]}})

# LLRs
H = [(0.5, -0.2), (-1.0, 0.1), (0.0, 3.0), (-0.0, -2.0)]
assert llr(H, 0.5) == [4.0, -8.0, 0.0, 0.0]
add("by_hand", "bpsk_demap_llr", {"symbols": enc_c(H), "noise_variance": 0.5},
    [4.0, -8.0, 0.0, 0.0], "4 Re(y)/N0 by hand: Q does not enter, 0 at I = 0", TOL)
G = [(0.3, 0.7), (-1.7, -0.4), (2.25, 0.0), (-0.01, 9.0)]
add("general", "bpsk_demap_llr", {"symbols": enc_c(G), "noise_variance": 0.3}, llr(G, 0.3),
    "|y + 1|^2 - |y - 1|^2 over N0 in exact fractions, rounded once", TOL)
L = [(3e16, -4e16), (-1e300, 1e300)]
add("large", "bpsk_demap_llr", {"symbols": enc_c(L), "noise_variance": 2.0}, llr(L, 2.0),
    "at |y| near 1e16 and 1e300 the squared distances round away their difference in doubles; "
    "exact fractions give 4 Re(y)/N0", TOL)
add("past_the_doubles", "bpsk_demap_llr", {"symbols": enc_c([(BIG, 0.0), (-BIG, 1.0)]),
                                           "noise_variance": 1.0},
    ["inf", "-inf"], "4 BIG is past the doubles: +-inf, as for the other demappers")
S = [(5e-324, 0.0), (-3 * 5e-324, 0.0)]
add("subnormal", "bpsk_demap_llr", {"symbols": enc_c(S), "noise_variance": 0.25}, llr(S, 0.25),
    "subnormal I: 16 and -48 times 2^-1074 exactly", TOL)
add("tiny_noise", "bpsk_demap_llr", {"symbols": enc_c([(0.5, 0.0)]), "noise_variance": 5e-324},
    ["inf"], "2/2^-1074 is past the doubles: +inf")
add("empty", "bpsk_demap_llr", {"symbols": [], "noise_variance": 1.0}, [], "no symbols")
err("zero_noise", "bpsk_demap_llr", "noise_variance must be positive",
    {"symbols": [1.0], "noise_variance": 0.0})
err("nan_noise", "bpsk_demap_llr", "noise_variance must be finite",
    {"symbols": [1.0], "noise_variance": "nan"})
err("inf_symbol", "bpsk_demap_llr", "symbols must be finite",
    {"symbols": {"re": [1.0], "im": ["inf"]}, "noise_variance": 1.0})

doc = {
    "schema": 1,
    "suite": "bpsk",
    "description": "BPSK mapping, hard decisions and max-log LLRs (conventions: Bits and symbols, "
                   "Soft demapping; ADR 0769).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "bpsk.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/bpsk.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
