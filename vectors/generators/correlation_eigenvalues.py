"""Writes vectors/cases/correlation_eigenvalues.json, stdlib only.

Correlation eigenvalues (conventions: correlation eigenvalues; ADR 0672): the eigenvalues of the
snapshot correlation matrix R = sum x_n x_n^H of the MUSIC pseudospectrum, largest first, in
sample units squared. Expected values are closed forms:

- an impulse in the middle of 2m - 1 samples puts one 1 on each diagonal element: R = I;
- an exponential a z^n with |z| = 1 gives R = K |a|^2 e e^H, e = (1, z, ..., z^(m-1)), K = N - m + 1
  snapshots: one eigenvalue K m |a|^2, the rest 0; forward-backward doubles it, since J conj(e)
  is e times a phase;
- two exponentials whose frequencies differ by d cycles per sample with d m and d K whole (d not
  whole) have orthogonal e and no cross terms: K m |a_1|^2 and K m |a_2|^2;
- the 2 x 2 cases are R written out by hand, eigenvalues by the quadratic formula.

Run from the repo root: python vectors/generators/correlation_eigenvalues.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import cmath
import json
import math
import pathlib
import sys

cases = []


def enc(x):
    if all(isinstance(v, float) for v in x):
        return x
    return {"re": [complex(v).real for v in x], "im": [complex(v).imag for v in x]}


def add(cid, x, m, want, why, fb=False):
    args = {"samples": enc(x), "order": m}
    if fb:
        args["forward_backward"] = True
    tol = {"abs": 1e-12 * max(want), "rel": 1e-12}
    cases.append({"id": f"correlation_eigenvalues.{cid}", "op": "correlation_eigenvalues",
                  "args": args, "expected": want, "tol": tol, "source": why})


def err(cid, why, **args):
    cases.append({"id": f"correlation_eigenvalues.{cid}", "op": "correlation_eigenvalues",
                  "args": args, "error": "invalid_argument", "source": why})


def exps(n, parts):
    return [sum(a * cmath.exp(2j * math.pi * f * k) for f, a in parts) for k in range(n)]


mid = [0.0, 0.0, 1.0, 0.0, 0.0]
add("impulse_middle", mid, 3, [1.0, 1.0, 1.0],
    "snapshots (0,0,1), (0,1,0), (1,0,0): R = I")
add("impulse_middle_forward_backward", mid, 3, [2.0, 2.0, 2.0], "R + J R J = 2 I", fb=True)
add("impulse_start", [1.0, 0.0, 0.0, 0.0, 0.0], 3, [1.0, 0.0, 0.0],
    "only the first snapshot is nonzero: R = diag(1, 0, 0)")
add("impulse_start_forward_backward", [1.0, 0.0, 0.0, 0.0, 0.0], 3, [1.0, 1.0, 0.0],
    "diag(1, 0, 0) + diag(0, 0, 1)", fb=True)
add("two_by_two", [1.0, 1.0, 0.0], 2, [(3 + math.sqrt(5)) / 2, (3 - math.sqrt(5)) / 2],
    "R = [[2, 1], [1, 1]]: (3 +- sqrt 5)/2")
add("two_by_two_complex", [1.0, 1j, 0.0], 2, [(3 + math.sqrt(5)) / 2, (3 - math.sqrt(5)) / 2],
    "R = [[2, -i], [i, 1]]: (3 +- sqrt 5)/2")
add("two_by_two_forward_backward", [1.0, 1.0, 0.0], 2, [5.0, 1.0],
    "[[2, 1], [1, 1]] + [[1, 1], [1, 2]] = [[3, 2], [2, 3]]: 5 and 1", fb=True)
one = exps(10, [(0.13, 1.5 * cmath.exp(0.4j))])
add("one_exponential", one, 4, [63.0, 0.0, 0.0, 0.0], "K = 7, m = 4, |a|^2 = 2.25: 63")
add("one_exponential_forward_backward", one, 4, [126.0, 0.0, 0.0, 0.0],
    "J conj(e) is e times a phase: 2 * 63", fb=True)
add("two_exponentials", exps(11, [(0.0, 1.0), (0.25, 0.5j)]), 4, [32.0, 8.0, 0.0, 0.0],
    "d = 1/4, m = 4, K = 8: 32 * 1 and 32 * 0.25")
add("real_cosine", [math.cos(2 * math.pi * k / 8 + 0.3) for k in range(11)], 4,
    [8.0, 8.0, 0.0, 0.0], "exponentials at -+1/8 with |a| = 1/2, d = 1/4, m = 4, K = 8: 8 and 8")
add("scale_large", [v * 2.0**500 for v in mid], 3, [2.0**1000] * 3,
    "the impulse times 2^500: R = 2^1000 I, which R of the unscaled samples could not hold")
add("scale_small", [v * 2.0**-500 for v in mid], 3, [2.0**-1000] * 3,
    "the impulse times 2^-500: R = 2^-1000 I")

err("overflow", "the impulse times 2^512: R = 2^1024 I overflows",
    samples=[v * 2.0**512 for v in mid], order=3)
err("order_one", "order must be at least 2", samples=[1.0, 0.5, 0.25], order=1)
err("order_past_n", "order must be at most the number of samples", samples=[1.0, 0.5], order=3)
err("all_zero", "samples must not all be 0", samples=[0.0, 0.0, 0.0], order=2)
err("nan_sample", "samples must be finite", samples=[1.0, "nan", 0.5], order=2)
err("inf_sample", "samples must be finite", samples=[1.0, "inf", 0.5], order=2)

doc = {
    "schema": 1,
    "suite": "correlation_eigenvalues",
    "description": "Correlation eigenvalues (conventions: correlation eigenvalues; ADR 0672).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "correlation_eigenvalues.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/correlation_eigenvalues.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
