"""Writes vectors/cases/alatalo_evenness.json, stdlib only.

Alatalo's evenness (conventions: Alatalo's evenness; ADR 0537): the shares of dyadic
values formed exactly, the logarithms and exponential in 700-digit decimal.

Run from the repo root: python vectors/generators/alatalo_evenness.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import decimal
import json
import pathlib
import random
import sys
from decimal import Decimal as D
from fractions import Fraction as Fr

decimal.getcontext().prec = 700  # shares near 2^-1000 next to one near 1
TOL = {"abs": 1e-14, "rel": 1e-13}
cases = []


def add(cid, x, why):
    v = [Fr(a) for a in x]
    total = sum(v)
    fr = [a / total for a in v]
    n2 = 1 / sum(f * f for f in fr)
    shares = [D(f.numerator) / D(f.denominator) for f in fr]
    n1 = (-sum(sh * sh.ln() for sh in shares if sh > 0)).exp()
    q = (D(n2.numerator) / D(n2.denominator) - 1) / (n1 - 1)
    cases.append(
        {
            "id": f"alatalo_evenness.{cid}",
            "op": "alatalo_evenness",
            "args": {"samples": x},
            "expected": float(q),
            "tol": TOL,
            "source": why,
        }
    )
    return q


def near(q, want):
    return abs(q - D(want)) < D("1e-40")


assert near(add("equal", [2.0] * 4, "four equal shares: (4 - 1)/(4 - 1) = 1"), 1)
assert near(add("equal_with_zero", [0.0, 2.0, 2.0], "two equal shares, a zero: 1/1 = 1"), 1)
assert near(
    add("halves", [0.5, 0.25, 0.25, 1.0], "shares 1/4, 1/8, 1/8, 1/2: (32/11 - 1)/(2^(7/4) - 1)"),
    (D(21) / D(11)) / (D(2) ** (D(7) / D(4)) - 1),
)
assert near(
    add("two", [3.0, 1.0], "shares 3/4, 1/4: (8/5 - 1)/(4/3^(3/4) - 1)"),
    (D(3) / D(5)) / (D(4) / D(3) ** (D(3) / D(4)) - 1),
)
add("ramp", [4.0, 1.0, 3.0, 2.0], "shares 4, 1, 3, 2 tenths")
add("dominant", [100.0, 1.0, 1.0], "shares 100/102, 1/102, 1/102")
rng = random.Random(537)
x = [rng.randint(0, 64) / 8 for _ in range(30)]
add("random", x, "30 values k/8, k from random.Random(537).randint(0, 64)")
add(
    "huge",
    [1e308, 9e307, 1e300],
    "values whose sum overflows a double: the result is that of the values scaled down",
)
add("dominant_2_60", [1.0, 2.0**60, 1.0],
    "one share within 2^-59 of 1: 1/sum s^2 - 1 and e^H - 1 are both near 2^-58, below the "
    "rounding of 1")
add("dominant_2_1000", [1.0, 1.0, 2.0**1000, 1.0],
    "three shares near 2^-1000: both differences from 1 are far below the rounding of 1, "
    "but the ratio is near 6/(3 (1000 ln 2 + 1)), finite")
q = add("subnormal_share", [1.0, 2.0**-1025],
        "a share of 2^-1025: 1 over it overflows a double, but -ln s = 1025 ln 2; the ratio "
        "is 2/(1025 ln 2 + 1) to far better than a double")
assert abs(q / (2 / (1025 * D(2).ln() + 1)) - 1) < D("1e-300")


def err(cid, why, **args):
    base = {"samples": [1.0, 2.0, 3.0]}
    base.update(args)
    cases.append(
        {
            "id": f"alatalo_evenness.{cid}",
            "op": "alatalo_evenness",
            "args": base,
            "error": "invalid_argument",
            "source": why,
        }
    )


err("empty", "the record needs a value", samples=[])
err("negative", "values must be at least 0", samples=[1.0, -0.5, 2.0])
err("all_zero", "the total must be positive", samples=[0.0, 0.0, 0.0])
err("single", "at least 2 positive shares", samples=[5.0])
err("one_positive", "at least 2 positive shares", samples=[0.0, 3.0, 0.0])

doc = {
    "schema": 1,
    "suite": "alatalo_evenness",
    "description": "Alatalo's evenness (conventions: Alatalo's evenness; ADR 0537).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "alatalo_evenness.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/alatalo_evenness.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
