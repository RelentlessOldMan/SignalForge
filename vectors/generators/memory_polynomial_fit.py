"""Writes vectors/cases/memory_polynomial_fit.json in exact fractions, using only the Python
standard library.

It does not import NumPy or SignalForge. The memory polynomial's least-squares fit (conventions:
Channel, Amplifier models, Memory polynomial fit; ADR 0797): the table a minimizing
sum_n |y[n] - sum_qk a[k][q] x[n-q] |x[n-q]|^k|^2, x 0 before the record. Every complex sample is
a Pythagorean triple over a power of two, so its modulus is exact and each basis entry
x[n-q] |x[n-q]|^k is an exact complex fraction; the normal equations B^H B a = B^H y are solved by
Gaussian elimination in exact complex fractions and only the answer is rounded to doubles. Where
the output was made by a table, the answer is that table; the small cases are also worked by hand
in their sources.

Run from the repo root: python vectors/generators/memory_polynomial_fit.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import math
import pathlib
import sys
from fractions import Fraction as F

OP = "memory_polynomial_fit"
TOL = {"abs": 1e-13, "rel": 1e-11}


class C:
    """An exact complex fraction."""

    def __init__(self, re, im=0):
        self.re, self.im = F(re), F(im)

    def __add__(self, o):
        return C(self.re + o.re, self.im + o.im)

    def __sub__(self, o):
        return C(self.re - o.re, self.im - o.im)

    def __mul__(self, o):
        return C(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)

    def __truediv__(self, o):
        d = o.re * o.re + o.im * o.im
        return C((self.re * o.re + self.im * o.im) / d, (self.im * o.re - self.re * o.im) / d)

    def conj(self):
        return C(self.re, -self.im)

    def is_zero(self):
        return self.re == 0 and self.im == 0


def modulus(z):
    """|z| exactly; every sample here has a rational modulus."""
    m2 = z.re * z.re + z.im * z.im
    rn, rd = math.isqrt(m2.numerator), math.isqrt(m2.denominator)
    assert rn * rn == m2.numerator and rd * rd == m2.denominator, "the modulus is not rational"
    return C(F(rn, rd))


def basis(xs, orders, delays):
    """Column q * orders + k holds x[n-q] |x[n-q]|^k, 0 for n < q."""
    cols = []
    for q in range(delays):
        for k in range(orders):
            col = []
            for t in range(len(xs)):
                if t < q:
                    col.append(C(0))
                    continue
                v = xs[t - q]
                for _ in range(k):
                    v = v * modulus(xs[t - q])
                col.append(v)
            cols.append(col)
    return cols


def model(xs, table):
    orders, delays = len(table), len(table[0])
    cols = basis(xs, orders, delays)
    y = [C(0) for _ in xs]
    for q in range(delays):
        for k in range(orders):
            for t, b in enumerate(cols[q * orders + k]):
                y[t] = y[t] + table[k][q] * b
    return y


def dot(u, v):
    s = C(0)
    for a, b in zip(u, v, strict=True):
        s = s + a.conj() * b
    return s


def least_squares(xs, ys, orders, delays):
    cols = basis(xs, orders, delays)
    m = len(cols)
    g = [[dot(ci, cj) for cj in cols] for ci in cols]
    h = [dot(ci, ys) for ci in cols]
    for i in range(m):  # Gauss-Jordan: the Gram matrix of independent columns is invertible
        p = next(r for r in range(i, m) if not g[r][i].is_zero())
        g[i], g[p], h[i], h[p] = g[p], g[i], h[p], h[i]
        for r in range(m):
            if r != i and not g[r][i].is_zero():
                f = g[r][i] / g[i][i]
                g[r] = [a - f * b for a, b in zip(g[r], g[i], strict=True)]
                h[r] = h[r] - f * h[i]
    a = [h[i] / g[i][i] for i in range(m)]
    return [[a[q * orders + k] for q in range(delays)] for k in range(orders)]


def z(v):
    """The value as written to the file: a double, or an exact fraction rounded to doubles."""
    if isinstance(v, C):
        return C(F(float(v.re)), F(float(v.im)))
    v = complex(v)
    return C(F(v.real), F(v.imag))


def cx(values):
    return {"re": [float(v.re) for v in values], "im": [float(v.im) for v in values]}


def case(cid, xs, ys, orders, delays, why, want=None, near=0):
    xs, ys = [z(v) for v in xs], [z(v) for v in ys]
    got = least_squares(xs, ys, orders, delays)
    if want is not None:  # the hand or generating table is the least-squares answer
        for grow, wrow in zip(got, want, strict=True):
            for g, w in zip(grow, wrow, strict=True):
                assert abs(g.re - w.re) <= near and abs(g.im - w.im) <= near, cid
    return {"id": f"{OP}.{cid}", "op": OP,
            "args": {"samples": cx(xs), "output": cx(ys), "orders": orders, "delays": delays},
            "expected": [cx(row) for row in got], "tol": TOL, "source": why}


def made(cid, xs, table, why):
    t = [[z(v) for v in row] for row in table]
    # the output is rounded to doubles as written, so the answer is the table to rounding
    return case(cid, xs, model([z(v) for v in xs], t), len(table), len(table[0]), why, t, 1e-14)


def error(cid, xs, ys, orders, delays, why):
    def enc(vs):
        return {"re": [v if isinstance(v, str) else complex(v).real for v in vs],
                "im": [0.0 if isinstance(v, str) else complex(v).imag for v in vs]}
    return {"id": f"{OP}.{cid}", "op": OP,
            "args": {"samples": enc(xs), "output": enc(ys), "orders": orders, "delays": delays},
            "error": "invalid_argument", "source": why}


# moduli 5, 5/4, 13/16, 2, 1/2, 3/8, 17/32, 1, 29/16
XS = [3 + 4j, 0.75 - 1j, 0.3125 + 0.75j, -2, 0.5j, -0.375, 0.25 + 0.46875j, -1j, -1.25 + 1.3125j]
cases = [
    case("one_coefficient", [1, 2], [1, 3], 1, 1,
         "by hand: a = sum conj(x) y / sum |x|^2 = (1 + 6)/5", [[C(F(7, 5))]]),
    case("one_complex", [1j, 1], [2, 1j], 1, 1,
         "by hand: conj(j) 2 + conj(1) j = -j, over |j|^2 + |1|^2 = 2", [[C(0, F(-1, 2))]]),
    case("two_delays", [2, 0, 0, 0, 0], [1, 1, 1, 1, 1], 1, 2,
         "by hand: columns [2,0,0,0,0] and [0,2,0,0,0], each coefficient 2/4",
         [[C(F(1, 2)), C(F(1, 2))]]),
    case("two_orders", [1, 2, 3], [2, 6, 12], 2, 1,
         "by hand: y = x + x |x| exactly, so the table is [[1], [1]]", [[C(1)], [C(1)]]),
    made("made_3x2", XS, [[1 - 0.25j, 0.125j], [-0.0625 + 0.03125j, 0.015625], [0.5j, -0.25]],
         "the normal equations in exact fractions on the output the table made by the definition, "
         "rounded to doubles: the table to within 1e-14"),
    case("noisy_2x2", XS, [0.5, -1j, 1 + 1j, 0.25, -0.75, 2, 0.5j, -1, 1.5 - 0.5j], 2, 2,
         "the normal equations solved in exact complex fractions"),
    case("square_2x2", XS[:4], [1, 1j, -1, 0.5], 2, 2,
         "the normal equations in exact fractions: four samples, four coefficients, the output "
         "met exactly"),
    case("real", [0.6, -1.3, 2, -0.5, 1.25, 0.8], [0.5, -0.75, 1, -0.25, 0.625, 0.375], 3, 1,
         "the normal equations in exact fractions: real samples and output give a real table"),
    case("zero_output", XS, [0] * len(XS), 2, 2, "by hand: a zero output fits the zero table",
         [[C(0), C(0)], [C(0), C(0)]]),
    case("envelope_powers_past_the_doubles", [2.0**350, 2.0**351, 3 * 2.0**350],
         [3 * 2.0**350, 14 * 2.0**350, 39 * 2.0**350], 3, 1,
         "by hand: x = c [1, 2, 3], y = x (1 + t + t^2) with t = |x|/c, c = 2^350: the table is "
         "[1, 1/c, 1/c^2], though x |x|^2 is past the doubles (ADR 0802)",
         [[C(1)], [C(F(1, 2**350))], [C(F(1, 2**700))]]),
    case("envelope_powers_below_the_doubles", [2.0**-370, 2.0**-369, 3 * 2.0**-370],
         [3 * 2.0**-370, 14 * 2.0**-370, 39 * 2.0**-370], 3, 1,
         "by hand: x = c [1, 2, 3], y = x (1 + t + t^2) with t = |x|/c, c = 2^-370: the table is "
         "[1, 1/c, 1/c^2], though x |x|^2 is below the doubles (ADR 0802)",
         [[C(1)], [C(2**370)], [C(2**740)]]),
    error("lengths_differ", [1, 2], [1], 1, 1, "output must have the same length as samples"),
    error("too_few", [1, 2, 3], [1, 2, 3], 2, 2, "there must be at least orders * delays samples"),
    error("empty", [], [], 1, 1, "there must be at least orders * delays samples"),
    error("orders_zero", [1, 2], [1, 2], 0, 1, "orders must be at least 1"),
    error("delays_zero", [1, 2], [1, 2], 1, 0, "delays must be at least 1"),
    error("samples_nan", [1, "nan"], [1, 2], 1, 1, "samples must be finite"),
    error("output_inf", [1, 2], [1, "inf"], 1, 1, "output must be finite"),
    error("powers_overflow", [1e200, 1], [1, 2], 2, 1,
          "x |x| spans 1e400, so the x = 1 entry is lost from its column: not determined"),
    error("zero_samples", [0, 0, 0], [1, 2, 3], 1, 1, "a zero column does not determine the table"),
    error("constant_envelope", [1, -1, 1, 1], [1, 2, 3, 4], 2, 1,
          "|x| = 1 everywhere makes x |x| equal x: the orders are not determined"),
    error("zero_delayed_column", [0, 0, 0, 0, 2], [1, 1, 1, 1, 1], 1, 2,
          "the delay-1 column is zero: not determined"),
]

doc = {
    "schema": 1,
    "suite": "memory_polynomial_fit",
    "description": "The memory polynomial's least-squares fit (conventions: Channel, Amplifier "
                   "models, Memory polynomial fit; ADR 0797).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "memory_polynomial_fit.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/memory_polynomial_fit.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
