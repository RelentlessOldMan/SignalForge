"""Writes vectors/cases/thiran_allpass.json, stdlib only.

Thiran allpass (conventions: Thiran allpass; ADR 0227). a_k = (-1)^k C(N, k)
prod_n (D - N + n) / (D - N + k + n) in exact fractions. Each case is checked against the DC group
delay of z^-N A(1/z) / A(z), N - 2 sum k a_k / sum a_k, which must be D; order 1 also against the
textbook a_1 = (1 - D) / (1 + D). Stability (ADR 0876): the exact coefficients rounded to doubles go
through the step-down in exact fractions; every expected design has each |k| below 1 by a margin,
and every rejected one has a first |k| of 1 or more.

Run from the repo root: python vectors/generators/thiran_allpass.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import math
import pathlib
import sys
from fractions import Fraction as Fr

TOL = {"abs": 1e-14, "rel": 1e-13}
cases = []


def thiran(d, n):
    a = [Fr(1)]
    for k in range(1, n + 1):
        v = Fr((-1) ** k * math.comb(n, k))
        for m in range(n + 1):
            v *= (d - n + m) / (d - n + k + m)
        a.append(v)
    assert a[0] == 1
    assert n - 2 * sum(k * ak for k, ak in enumerate(a)) / sum(a) == d, (d, n)
    return a


def step_down(a):
    """The first |k_m| >= 1 of the step-down on a (exact fractions), as (m, k), or the smallest
    1 - |k| when every |k| < 1."""
    cur, least = list(a), Fr(1)
    for m in range(len(a) - 1, 0, -1):
        k = cur[m]
        if abs(k) >= 1:
            return m, k
        least = min(least, 1 - abs(k))
        cur = [(cur[j] - k * cur[m - j]) / (1 - k * k) for j in range(m)]
    return least


def rounded(a):
    return [Fr(float(v)) for v in a]


def add(cid, d, n, why, margin=Fr(1, 10**6)):
    a = thiran(d, n)
    assert step_down(rounded(a)) > margin, (cid, step_down(rounded(a)))
    cases.append({"id": f"thiran_allpass.{cid}", "op": "thiran_allpass",
                  "args": {"delay": float(d), "order": n}, "expected": [float(v) for v in a],
                  "tol": TOL, "source": why})
    return a


assert add("first_order", Fr(1, 2), 1, "order 1, D = 1/2: a_1 = (1 - D)/(1 + D) = 1/3") == [
    1, Fr(1, 3)]
assert add("pure_delay", Fr(3), 3, "D = N: the pure delay z^-3") == [1, 0, 0, 0]
add("second_order", Fr(3, 2), 2, "order 2, D = 3/2")
add("third_order", Fr(13, 4), 3, "order 3, D = 13/4")
add("near_limit", Fr(41, 40), 2, "order 2, D = 1.025, just above N - 1")
add("order_six", Fr(57, 10), 6, "order 6, D = 5.7")
add("small_delay", Fr(1e-15), 1, "order 1, D = 1e-15: a_1 = (1 - D)/(1 + D) = 1 - 2e-15 to rounding",
    margin=Fr(1, 10**15))
add("large_order_eight", Fr(107), 8, "order 8, D = 107: poles near z = 1 but inside")
add("large_order_twenty", Fr(39), 20, "order 20, D = 39: poles near z = 1 but inside")


def err(cid, why, **args):
    cases.append({"id": f"thiran_allpass.{cid}", "op": "thiran_allpass", "args": args,
                  "error": "invalid_argument", "source": why})


err("at_limit", "delay must be greater than order - 1", delay=1.0, order=2)
err("below_limit", "delay must be greater than order - 1", delay=0.5, order=2)
err("order_zero", "order must be at least 1", delay=0.5, order=0)
err("nan_delay", "delay must be finite", delay="nan", order=2)
err("inf_delay", "delay must be finite", delay="inf", order=2)
# ADR 0875: at a subnormal D the ratio (D - 1)/D overflowed and a_1 came back infinite
err("delay_subnormal", "a_1 = -(D - 1)/(D + 1) is about 1, but (D - 1)/D = -2e323 at D = 5e-324 "
    "is past the doubles", delay=5e-324, order=1)
err("delay_tiny", "(D - 1)/D = -1e310 at D = 1e-310 is past the doubles", delay=1e-310, order=1)
# ADR 0876: a design whose rounded coefficients put a pole on or outside the unit circle
for cid, d, n, why in (
    ("tiny_delay", Fr(1e-17), 1, "a_1 = (1 - D)/(1 + D) = 1 - 2e-17 rounds to 1: a pole on the circle"),
    ("small_delay_pole", Fr(2e-17), 1, "a_1 = 1 - 4e-17 rounds to 1: a pole on the circle"),
    ("huge_delay", Fr(10**20), 1, "a_1 = -(D - 1)/(D + 1) rounds to -1: a pole on the circle"),
    ("huge_delay_order_three", Fr(10**20), 3, "a rounds to (1 - z^-1)^3: a triple pole at z = 1"),
    ("large_delay_order_eight", Fr(10**6), 8, "poles crowd at z = 1; rounding puts some outside"),
    ("large_delay_order_twenty", Fr(10**4), 20, "poles crowd at z = 1; rounding puts some outside"),
):
    bad = step_down(rounded(thiran(d, n)))
    assert isinstance(bad, tuple) and (abs(bad[1]) == 1 or abs(bad[1]) > Fr(1001, 1000)), (cid, bad)
    err(cid, f"{why} (exact coefficients rounded to doubles: |k_{bad[0]}| = "
        f"{float(abs(bad[1])):.4g} in the exact step-down)", delay=float(d), order=n)

doc = {
    "schema": 1,
    "suite": "thiran_allpass",
    "description": "Thiran allpass (conventions: Thiran allpass; ADR 0227).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "thiran_allpass.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/thiran_allpass.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
