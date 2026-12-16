"""Writes vectors/cases/zadoff_chu.json from first principles, using only the Python standard
library. It does not import NumPy or SignalForge.

- zadoff_chu: x[n] = exp(-j pi u n (n + c_f + 2q) / N), c_f = N mod 2, n = 0 .. N - 1, for a root
  u in 1 .. N - 1 coprime to N (conventions: Zadoff-Chu sequences; ADR 0905). The phase index
  u n (n + c_f + 2q) is taken exactly as a Python integer and reduced mod 2N; cos and sin of
  pi k / N are summed as Taylor series in 50-digit decimal. The generator checks that every
  sequence has |x| = 1 and a cyclic autocorrelation of 0 at every nonzero lag (Chu, 1972), and
  that the LTE primary synchronization sequences written with 3GPP TS 36.211's own two-part formula
  are the length-63 sequences with element 31 removed.

Run from the repo root: python vectors/generators/zadoff_chu.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write (numbers
within 1e-14, since C math libraries can differ in the last bit).
"""

import cmath
import json
import math
import pathlib
import sys
from decimal import Decimal, getcontext

getcontext().prec = 50
PI = Decimal("3.14159265358979323846264338327950288419716939937510582097494459230781640628620899")
cases = []


def cos_sin(k, n):
    """cos and sin of pi k / n by Taylor series, k / n reduced into [-1, 1) first."""
    k %= 2 * n
    if k >= n:
        k -= 2 * n
    t = PI * Decimal(k) / Decimal(n)
    c, s, term, i = Decimal(0), Decimal(0), Decimal(1), 0
    while True:
        if i % 4 == 0:
            c += term
        elif i % 4 == 1:
            s += term
        elif i % 4 == 2:
            c -= term
        else:
            s -= term
        i += 1
        term = term * t / i
        if abs(term) < Decimal("1e-45"):
            return float(c), float(s)


def zc(u, n, q=0):
    out = []
    for i in range(n):
        c, s = cos_sin(u * i * (i + n % 2 + 2 * q), n)
        out.append(complex(c, -s))
    return out


def check(x):
    n = len(x)
    assert all(abs(abs(v) - 1) < 1e-14 for v in x)
    for lag in range(1, n):
        r = sum(x[i] * x[(i + lag) % n].conjugate() for i in range(n))
        assert abs(r) < 1e-11 * n, (n, lag, r)


def cplx(x):
    return {"re": [v.real for v in x], "im": [v.imag for v in x]}


def case(name, u, n, why, q=None):
    x = zc(u, n, 0 if q is None else q)
    check(x)
    args = {"root": u, "length": n} | ({} if q is None else {"q": q})
    cases.append({"id": f"zadoff_chu.{name}", "op": "zadoff_chu", "args": args,
                  "expected": cplx(x), "tol": {"abs": 1e-12, "rel": 0},
                  "source": why})


def err(name, args, why):
    cases.append({"id": f"zadoff_chu.{name}", "op": "zadoff_chu", "args": args,
                  "error": "invalid_argument", "source": why})


# 3GPP TS 36.211 6.11.1.1: d_u(n) = exp(-j pi u n (n + 1) / 63) for n = 0 .. 30 and
# exp(-j pi u (n + 1) (n + 2) / 63) for n = 31 .. 61, roots 25, 29 and 34
for u in (25, 29, 34):
    d = [cmath.exp(-1j * math.pi * u * i * (i + 1) / 63) for i in range(31)]
    d += [cmath.exp(-1j * math.pi * u * (i + 1) * (i + 2) / 63) for i in range(31, 62)]
    x = zc(u, 63)
    assert all(abs(a - b) < 1e-12 for a, b in zip(d, x[:31] + x[32:], strict=True))

case("two_by_hand", 1, 2, "by hand: even N, u n^2 / 2 = 0, 1/2, so [1, -j]")
case("three_by_hand", 1, 3, "by hand: odd N, u n (n + 1) / 3 = 0, 2/3, 2, so "
     "[1, exp(-j 2 pi/3), 1]")
case("four_by_hand", 1, 4, "by hand: n^2 / 4 = 0, 1/4, 1, 9/4, so "
     "[1, exp(-j pi/4), -1, exp(-j pi/4)]")
case("four_root3_q1", 3, 4, "by hand: 3 n (n + 2) mod 8 = 0, 1, 0, 5, so [1, exp(-j pi/4), 1, "
     "exp(-j 5 pi/4)]", q=1)
for u in (25, 29, 34):
    case(f"lte_pss_root{u}", u, 63, f"3GPP TS 36.211 6.11.1.1, root {u}: the primary "
         "synchronization sequence is this one with element 31 removed (checked in the generator)")
case("prach_139", 1, 139, "the definition, exact phase index, 50-digit cos and sin; N = 139 is "
     "LTE's short PRACH length")
case("prach_839", 129, 839, "the definition, exact phase index, 50-digit cos and sin; N = 839 is "
     "LTE's long PRACH length")
case("composite_q_negative", 7, 12, "the definition with q = -5, exact phase index (Python's mod "
     "of a negative product), 50-digit cos and sin", q=-5)
case("odd_q_large", 2, 9, "the definition with q = 1000000, exact phase index, "
     "50-digit cos and sin", q=1000000)
case("even_composite", 5, 16, "the definition, exact phase index, 50-digit cos and sin")
err("length_one", {"root": 1, "length": 1}, "length must be at least 2: no root lies in 1 .. N - 1")
err("length_zero", {"root": 1, "length": 0}, "length must be at least 2")
err("length_huge", {"root": 1, "length": 2**30 + 1}, "length above 2^30 is refused")
err("root_zero", {"root": 0, "length": 5}, "root must be at least 1")
err("root_negative", {"root": -1, "length": 5}, "root must be at least 1")
err("root_equals_length", {"root": 5, "length": 5}, "root must be below length")
err("root_not_coprime", {"root": 2, "length": 4}, "gcd(2, 4) = 2: the root must be coprime to N")
err("root_not_coprime_odd", {"root": 3, "length": 9}, "gcd(3, 9) = 3")
err("length_before_root", {"root": 0, "length": 1}, "both bad: length is checked first, as in C#")

doc = {
    "schema": 1,
    "suite": "zadoff_chu",
    "description": "Zadoff-Chu sequences (conventions: Zadoff-Chu sequences; ADR 0905).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "zadoff_chu.json"


def same(a, b):
    if isinstance(a, dict) and isinstance(b, dict):
        return a.keys() == b.keys() and all(same(a[k], b[k]) for k in a)
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(same(x, y) for x, y in zip(a, b, strict=True))
    if isinstance(a, int | float) and isinstance(b, int | float) and not isinstance(a, bool):
        return abs(a - b) <= 1e-14 * max(1.0, abs(b))
    return a == b


if "--check" in sys.argv[1:]:
    if not same(json.loads(out.read_text(encoding="utf-8")), json.loads(json.dumps(doc))):
        sys.exit(f"{out} is out of date: run python vectors/generators/zadoff_chu.py")
    print(f"{out} is up to date")
    sys.exit(0)
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
out.write_text(head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n", encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
