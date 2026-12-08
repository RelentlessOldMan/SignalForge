"""Writes vectors/cases/lowess_span.json, stdlib only.

The LOWESS span of a fraction of the samples (conventions: LOWESS; ADR 0748):
floor(fraction * length + 2^-23), at least 2 and at most length, in exact rational arithmetic
on the double's exact value (Fraction(float) is exact).

Hand check: the double nearest 0.3 is 0.299999999999999988897769753748..., so 0.3 of 10 is
2.99999999999999988898 and with 2^-23 = 0.000000119... it floors to 3; a plain floor would give 2.
0.25 of 10 is exactly 2.5: floor 2. 0.01 of 10 is 0.1: floor 0, raised to 2.

Run from the repo root: python vectors/generators/lowess_span.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import math
import pathlib
import sys
from fractions import Fraction as Fr


def span(f, n):
    return min(max(math.floor(Fr(f) * n + Fr(1, 2**23)), 2), n)


assert span(0.3, 10) == 3 and math.floor(Fr(0.3) * 10) == 2
assert span(0.25, 10) == 2 and span(0.01, 10) == 2

cases = []


def case(cid, f, n, source):
    cases.append({"id": f"lowess_span.{cid}", "op": "lowess_span",
                  "args": {"fraction": f, "length": n}, "expected": span(f, n),
                  "tol": {"abs": 0, "rel": 0}, "source": source})


def err(cid, source, **args):
    cases.append({"id": f"lowess_span.{cid}", "op": "lowess_span", "args": args,
                  "error": "invalid_argument", "source": source})


case("three_tenths_of_ten", 0.3, 10, "hand: 2.99999999999999988898 + 2^-23 floors to 3")
case("seven_tenths_of_ten", 0.7, 10, "exact: 6.99999999999999955591 + 2^-23 floors to 7")
case("two_thirds_of_nine", 2 / 3, 9, "exact: 5.99999999999999966693 + 2^-23 floors to 6")
case("a_quarter_of_ten", 0.25, 10, "hand: exactly 2.5, floor 2")
case("a_half_of_seven", 0.5, 7, "hand: exactly 3.5, floor 3")
case("all_of_ten", 1.0, 10, "hand: 10")
case("all_of_two", 1.0, 2, "hand: 2")
case("raised_to_two", 0.01, 10, "hand: 0.1 floors to 0, raised to 2")
case("smallest_fraction", 5e-324, 2, "hand: far below 1, raised to 2")
case("subnormal_of_the_largest", 2.0**-1000, 2**31 - 1, "exact: below 1, raised to 2")
case("tiny_of_the_largest", 2.0**-60, 2**31 - 1, "exact: 2^-29 below 1, raised to 2")
case("power_of_two_of_the_largest", 2.0**-8, 2**31 - 1, "exact: 8388607.996..., floor")
case("a_tenth_of_the_largest", 0.1, 2**31 - 1, "exact: 214748364.7, floor")
case("all_of_the_largest", 1.0, 2**31 - 1, "hand: the length")
case("almost_all_of_a_thousand", 0.999, 1000, "exact: 998.99999999999999911 + 2^-23 floors to 999")
n = 1 << 20
case("allowance_inside", 0.75 - 2.0**-45, n, "exact: 3n/4 - 2^-25, within 2^-23: 3n/4")
case("allowance_at", 0.75 - 2.0**-43, n, "exact: 3n/4 - 2^-23, at the allowance: 3n/4")
case("allowance_beyond", 0.75 - 2.0**-42, n, "exact: 3n/4 - 2^-22, beyond it: 3n/4 - 1")
case("quarter_below", (3 * n - 1) / (4 * n), n, "exact: 3n/4 - 1/4, floor 3n/4 - 1")
err("zero_fraction", "fraction above 0", fraction=0.0, length=10)
err("negative_fraction", "fraction above 0", fraction=-0.1, length=10)
err("fraction_above_one", "fraction at most 1", fraction=1.0000000000000002, length=10)
err("nan_fraction", "fraction is a number", fraction="nan", length=10)
err("infinite_fraction", "fraction is finite", fraction="inf", length=10)
err("length_one", "length at least 2", fraction=0.5, length=1)
err("length_zero", "length at least 2", fraction=0.5, length=0)
err("negative_length", "length at least 2", fraction=0.5, length=-3)

check = "--check" in sys.argv[1:]
doc = {"schema": 1, "suite": "lowess_span",
       "description": "The LOWESS span of a fraction of the samples (conventions: LOWESS; ADR 0748).",
       "cases": cases}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "lowess_span.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if check:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/lowess_span.py")
    print(f"{out} is up to date")
else:
    out.write_text(text, encoding="utf-8", newline="\n")
    print(f"wrote {out} ({len(cases)} cases)")
