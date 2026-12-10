"""Writes vectors/cases/generalized_memory_polynomial.json from the definition, using only the
Python standard library.

It does not import NumPy or SignalForge. Morgan's generalized memory polynomial (conventions:
Channel, Amplifier models, Generalized memory polynomial; ADR 0796):
y[n] = sum_kq a[k][q] x[n-q] |x[n-q]|^k + sum_kqm b[k][q][m] x[n-q] |x[n-q-m-1]|^(k+1)
       + sum_kqm c[k][q][m] x[n-q] |x[n-q+m+1]|^(k+1),
x 0 outside the record, each term computed on its own with a library power and summed
straight from the definition; the small cases are also worked by hand in their sources.

Run from the repo root: python vectors/generators/generalized_memory_polynomial.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import pathlib
import sys

OP = "generalized_memory_polynomial"
TOL = {"abs": 1e-13, "rel": 1e-12}


def cx(values):
    return {"re": [complex(v).real for v in values], "im": [complex(v).imag for v in values]}


def gmp(xs, a, b=None, c=None):
    n = len(xs)

    def x(i):
        return xs[i] if 0 <= i < n else 0j

    y = []
    for t in range(n):
        s = 0j
        for k, row in enumerate(a):
            for q, coef in enumerate(row):
                s += coef * x(t - q) * abs(x(t - q)) ** k
        for table, sign in ((b, 1), (c, -1)):
            for k, plane in enumerate(table or []):
                for q, row in enumerate(plane):
                    for m, coef in enumerate(row):
                        s += coef * x(t - q) * abs(x(t - q - sign * (m + 1))) ** (k + 1)
        y.append(s)
    return y


def case(cid, xs, a, b, c, why, want=None):
    args = {"samples": cx(xs), "aligned": [cx(row) for row in a]}
    if b is not None:
        args["lagging"] = [[cx(row) for row in plane] for plane in b]
    if c is not None:
        args["leading"] = [[cx(row) for row in plane] for plane in c]
    got = gmp(xs, a, b, c)
    if want is not None:  # the hand values agree with the definition's sum
        assert all(abs(g - w) <= 1e-12 * max(1, abs(w)) for g, w in zip(got, want, strict=True)), cid
    return {"id": f"{OP}.{cid}", "op": OP, "args": args, "expected": cx(got), "tol": TOL,
            "source": why}


def by_hand(cid, xs, a, b, c, want, why):
    """A case whose powers leave the doubles though every term is one: the definition's products
    would give NaN or infinity, so the expected values are worked by hand (ADR 0800)."""
    out = case(cid, [1.0] * len(xs), a, b, c, why)  # the shape of the arguments only
    out["args"]["samples"] = cx(xs)
    out["expected"] = cx(want)
    return out


def error(cid, a, b, c, why):
    args = {"samples": cx([1 + 0j, 0.5j]), "aligned": a}
    if b is not None:
        args["lagging"] = b
    if c is not None:
        args["leading"] = c
    return {"id": f"{OP}.{cid}", "op": OP, "args": args, "error": "invalid_argument",
            "source": why}


XS = [1 + 2j, -3 + 0j, 0.5j, 2 - 1j]
T = 2.0**700
LONG = [0.3 - 0.1j, -0.7 + 0.2j, 0.05 + 0.9j, 1.1 + 0j, -0.4 - 0.6j, 0.25j, 0.8 - 0.3j]
cases = [
    case("aligned_only", XS, [[1, 0.2j], [0, 0], [-0.1 + 0.05j, 0]], None, None,
         "the definition: no cross terms is the memory polynomial"),
    case("lagging_one", XS, [[1]], [[[1]]], None,
         "by hand: y = x[n] + x[n] |x[n-1]|: 1+2j, -3 - 3 sqrt5, 0.5j + 1.5j, 2-j + (2-j)/2",
         [1 + 2j, -3 - 3 * 5**0.5, 2j, 3 - 1.5j]),
    case("leading_one", XS, [[1]], None, [[[1]]],
         "by hand: y = x[n] + x[n] |x[n+1]|: 4+8j, -4.5, 0.5j + 0.5j sqrt5, 2-j (x after the "
         "record is 0)",
         [4 + 8j, -4.5 + 0j, 0.5j * (1 + 5**0.5), 2 - 1j]),
    case("lagging_delayed_shift2", XS, [[0]], [[[0, 0], [0, 0.5]]], None,
         "by hand: y = 0.5 x[n-1] |x[n-3]|: 0, 0, 0, 0.5 (0.5j) |1+2j| = 0.25j sqrt5",
         [0j, 0j, 0j, 0.25j * 5**0.5]),
    case("leading_square", XS, [[0]], None, [[[0]], [[2j]]],
         "by hand: y = 2j x[n] |x[n+1]|^2: 2j (1+2j) 9, 2j (-3) 0.25 = -1.5j, 2j (0.5j) 5 = -5, 0",
         [(1 + 2j) * 18j, -1.5j, -5 + 0j, 0j]),
    case("full", LONG,
         [[0.95 - 0.05j, 0.1 + 0.02j], [0.02j, 0], [-0.12 + 0.03j, 0.01]],
         [[[0.03 + 0.01j, -0.02], [0.01j, 0.005]], [[-0.04, 0.01 + 0.01j], [0.002, -0.003j]]],
         [[[0.02 - 0.01j, 0.01j], [-0.01, 0.004]], [[0.015, -0.006 + 0.002j], [0.001j, 0.002]]],
         "the definition: a 3-by-2 aligned table and 2-by-2-by-2 lagging and leading ones, "
         "each term on its own"),
    case("one_sample", [0.6 - 0.8j], [[1, 1]], [[[1]]], [[[1]]],
         "by hand: one sample, every other sample 0: y = x"),
    case("empty", [], [[1]], [[[1]]], [[[1]]], "by hand: no samples in, none out"),
    by_hand("lagging_power_past_the_doubles", [T, 1 / T], [[0]], [[[0]], [[1]]], None, [0, T],
            "by hand: x[1] |x[0]|^2 = 2^-700 2^1400 = 2^700, though |x[0]|^2 is past the doubles"),
    by_hand("leading_power_past_the_doubles", [1 / T, T], [[0]], None, [[[0]], [[1]]], [T, 0],
            "by hand: x[0] |x[1]|^2 = 2^-700 2^1400 = 2^700, though |x[1]|^2 is past the doubles"),
    by_hand("zero_coefficient_on_a_power_past_the_doubles", [T, 1.0], [[0]], [[[1]], [[0]]],
            None, [0, T], "by hand: 1 |2^700| = 2^700, and 0 times 1 |2^700|^2 adds nothing"),
    error("aligned_empty", [], None, None, "aligned must have a row"),
    error("lagging_empty", [cx([1])], [], None, "lagging must have a plane"),
    error("lagging_ragged", [cx([1])], [[cx([1]), cx([1, 2])]], None,
          "lagging's rows must have the same length"),
    error("leading_planes_differ", [cx([1])], None, [[cx([1])], [cx([1]), cx([1])]],
          "leading's planes must have the same shape"),
    error("lagging_row_empty", [cx([1])], [[cx([])]], None, "lagging's rows must not be empty"),
    error("leading_inf", [cx([1])], None, [[{"re": ["inf"], "im": [0.0]}]],
          "leading must be finite"),
    error("lagging_nan", [cx([1])], [[{"re": [0.0], "im": ["nan"]}]], None,
          "lagging must be finite"),
    error("aligned_inf", [{"re": ["inf"], "im": [0.0]}], [[cx([1])]], None,
          "aligned must be finite"),
]

doc = {
    "schema": 1,
    "suite": "generalized_memory_polynomial",
    "description": "Morgan's generalized memory polynomial (conventions: Channel, Amplifier "
                   "models, Generalized memory polynomial; ADR 0796).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "generalized_memory_polynomial.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/generalized_memory_polynomial.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
