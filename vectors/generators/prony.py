"""Writes vectors/cases/prony.json, stdlib only.

Prony's method (conventions: Prony's method; ADR 0711). For noise-free samples
x[n] = sum_k h_k z_k^n with p distinct nonzero poles z_k, nonzero amplitudes h_k and at least
2p samples, the method gives back the z_k and h_k. So each case chooses poles and amplitudes
with rational real and imaginary parts, computes the samples from them in exact rational
arithmetic, and expects the chosen poles and amplitudes, in the conventions' order (ascending
angle in (-pi, pi], ties by ascending magnitude). The samples are rounded to doubles, so the
tolerance allows rounding times the fit's condition. Hand check: x = (2, 1, 1/2, 1/4), order 1:
the prediction x[n] + a x[n - 1] = 0 holds exactly with a = -1/2, so the pole is 1/2, and
h z^0 = x[0] gives the amplitude 2.

Run from the repo root: python vectors/generators/prony.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import math
import pathlib
import sys
from fractions import Fraction as Fr

TOL = {"abs": 1e-12, "rel": 1e-11}
cases = []


def mul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def samples(poles, amps, n):
    """x[n] = sum_k h_k z_k^n, exactly; poles and amplitudes are (re, im) Fraction pairs."""
    out = []
    powers = [(Fr(1), Fr(0)) for _ in poles]
    for _ in range(n):
        re = im = Fr(0)
        for k, h in enumerate(amps):
            t = mul(h, powers[k])
            re, im = re + t[0], im + t[1]
        out.append((re, im))
        powers = [mul(w, z) for w, z in zip(powers, poles)]
    return out


def key(z):
    a = math.atan2(z[1], z[0])
    return (math.pi if a == -math.pi else a, math.hypot(z[0], z[1]))


def cx(v):
    return (Fr(v[0]), Fr(v[1])) if isinstance(v, tuple) else (Fr(v), Fr(0))


def add(cid, poles, amps, n, why, real=False, scale=0, tol=TOL):
    poles, amps = [cx(z) for z in poles], [cx(h) for h in amps]
    assert len(set(poles)) == len(poles) and all(z != (0, 0) for z in poles + amps)
    assert n >= 2 * len(poles)
    x = [(re * Fr(2) ** scale, im * Fr(2) ** scale) for re, im in samples(poles, amps, n)]
    if real:
        assert all(im == 0 for _, im in x)
        args = [float(re) for re, _ in x]
    else:
        args = {"re": [float(re) for re, _ in x], "im": [float(im) for _, im in x]}
    pairs = sorted(zip(poles, amps), key=lambda zh: key((float(zh[0][0]), float(zh[0][1]))))
    keys = [key((float(z[0]), float(z[1]))) for z, _ in pairs]
    assert len(set(keys)) == len(keys)
    expected = {
        "poles": {"re": [float(z[0]) for z, _ in pairs], "im": [float(z[1]) for z, _ in pairs]},
        "amplitudes": {"re": [float(h[0] * Fr(2) ** scale) for _, h in pairs],
                       "im": [float(h[1] * Fr(2) ** scale) for _, h in pairs]},
    }
    cases.append({"id": f"prony.{cid}", "op": "prony", "args": {"samples": args, "order": len(poles)},
                  "expected": expected, "tol": tol, "source": why})


h = Fr(1, 2)
assert samples([cx(h)], [cx(2)], 4) == [(Fr(2), 0), (Fr(1), 0), (h, 0), (Fr(1, 4), 0)]
add("hand_one", [h], [2], 4, "hand derivation above: pole 1/2, amplitude 2", real=True)
add("one_complex", [(0, 1)], [(1, 1)], 3, "x[n] = (1 + i) i^n, exact: pole i, amplitude 1 + i")
d3, d4 = Fr(3, 10), Fr(4, 10)
add("damped_cosine", [(d3, d4), (d3, -d4)], [1, 1], 8,
    "x[n] = 2 Re((0.3 + 0.4i)^n), exact: conjugate poles, amplitudes 1 and 1", real=True)
add("two_real", [h, Fr(-3, 4)], [1, -2], 6,
    "x[n] = 0.5^n - 2 (-0.75)^n, exact: angles 0 and pi", real=True)
add("same_angle", [h, Fr(1, 4)], [3, -1], 5,
    "x[n] = 3 (0.5)^n - 0.25^n, exact: both at angle 0, so ordered by magnitude", real=True)
add("three_complex", [1, (Fr(3, 5), Fr(4, 5)), (Fr(-4, 5), Fr(3, 5))],
    [1, (0, h), (Fr(-1, 4), 1)], 9, "three undamped complex modes, exact")
add("growing", [Fr(5, 4), (Fr(3, 5), Fr(-4, 5))], [2, -1], 4,
    "a growing real pole and a unit pole, N = 2p exactly, exact")
q1, q2 = Fr(48, 100), Fr(64, 100)
add("real_four", [Fr(9, 10), Fr(-1, 2), (q1, q2), (q1, -q2)], [1, h, (Fr(1, 4), h), (Fr(1, 4), -h)],
    12, "two real poles and a damped conjugate pair, |z| = 0.8, exact", real=True)
add("huge_scale", [h, Fr(-3, 4)], [1, -2], 6,
    "two_real times 2^1000: the poles stay, the amplitudes scale, exact", real=True, scale=1000,
    tol={"abs": 0.0, "rel": 1e-11})
add("tiny_scale", [h, Fr(-3, 4)], [1, -2], 6,
    "two_real times 2^-1000: the poles stay, the amplitudes scale, exact", real=True, scale=-1000,
    tol={"abs": 0.0, "rel": 1e-11})


def err(cid, why, **args):
    cases.append({"id": f"prony.{cid}", "op": "prony", "args": args, "error": "invalid_argument",
                  "source": why})


err("order_zero", "order must be at least 1", samples=[1.0, 0.5, 0.25], order=0)
err("order_negative", "order must be at least 1", samples=[1.0, 0.5, 0.25], order=-1)
err("too_few", "at least 2 order samples", samples=[1.0, 0.5, 0.25], order=2)
err("empty", "at least 2 order samples", samples=[], order=1)
err("nan_sample", "samples must be finite", samples=[1.0, "nan", 0.25, 0.125], order=1)
err("inf_sample", "samples must be finite", samples=[1.0, 0.5, "inf", 0.125], order=1)
err("all_zero", "all-zero samples make R's first diagonal entry exactly 0",
    samples=[0.0, 0.0, 0.0, 0.0], order=1)
err("all_zero_complex", "all-zero samples make R's first diagonal entry exactly 0",
    samples={"re": [0.0] * 4, "im": [0.0] * 4}, order=2)

check = "--check" in sys.argv[1:]
doc = {"schema": 1, "suite": "prony",
       "description": "Prony's method (conventions: Prony's method; ADR 0711).", "cases": cases}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "prony.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if check:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/prony.py")
    print(f"{out} is up to date")
else:
    out.write_text(text, encoding="utf-8", newline="\n")
    print(f"wrote {out} ({len(cases)} cases)")
