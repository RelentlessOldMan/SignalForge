"""Writes vectors/cases/min_norm.json, stdlib only.

Minimum-norm pseudospectrum (conventions: minimum-norm pseudospectrum; ADR 0676). For noise-free
tones the range of R is the span of their steering vectors a_j (as for MUSIC, music.py), so the
noise projector is P = I − A G⁻¹ Aᴴ, G = AᴴA, solved here by Gaussian elimination; d = P u1 /
(P u1)[0] and the value is 1 / |e(f)ᴴ d|². With m = 2 and one tone at f0, d = (1, −e^(2πi f0/fs))
and the value is 1 / (4 sin²(π(f − f0)/fs)), checked below.

Run from the repo root: python vectors/generators/min_norm.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import cmath
import json
import math
import pathlib
import sys

TOL = {"abs": 1e-9, "rel": 1e-9}
cases = []


def steer(f, fs, m):
    return [cmath.exp(2j * math.pi * (f / fs) * i) for i in range(m)]


def dot(a, b):
    """aᴴ b."""
    return sum(x.conjugate() * y for x, y in zip(a, b))


def solve(g, b):
    n = len(b)
    a = [row[:] + [b[i]] for i, row in enumerate(g)]
    for c in range(n):
        piv = max(range(c, n), key=lambda r: abs(a[r][c]))
        a[c], a[piv] = a[piv], a[c]
        for r in range(n):
            if r != c:
                k = a[r][c] / a[c][c]
                a[r] = [x - k * y for x, y in zip(a[r], a[c])]
    return [a[i][n] / a[i][i] for i in range(n)]


def pseudo(basis, fs, m, freqs):
    """1 / |e(f)ᴴ d|² for the noise subspace orthogonal to span(basis)."""
    g = [[dot(u, v) for v in basis] for u in basis]
    y = solve(g, [u[0].conjugate() for u in basis])  # G⁻¹ Aᴴ u1
    col = [(1.0 if i == 0 else 0.0) - sum(yj * u[i] for yj, u in zip(y, basis)) for i in range(m)]
    d = [v / col[0].real for v in col]
    return [1 / abs(dot(steer(f, fs, m), d)) ** 2 for f in freqs]


def tones(n, fs, parts):
    return [sum(a * cmath.exp(2j * math.pi * (f / fs) * k) for f, a in parts) for k in range(n)]


def enc(x):
    if all(v.imag == 0 for v in x):
        return [v.real for v in x]
    return {"re": [v.real for v in x], "im": [v.imag for v in x]}


def add(cid, x, fs, freqs, p, m, want, why, fb=False):
    args = {"samples": enc(x), "sample_rate": fs, "frequencies": freqs, "num_signals": p,
            "order": m}
    if fb:
        args["forward_backward"] = True
    cases.append({"id": f"min_norm.{cid}", "op": "min_norm_pseudospectrum", "args": args,
                  "expected": want, "tol": TOL, "source": why})


def err(cid, why, **args):
    cases.append({"id": f"min_norm.{cid}", "op": "min_norm_pseudospectrum", "args": args,
                  "error": "invalid_argument", "source": why})


# m = 2, one tone: the closed form
f0 = 0.13
x = tones(12, 1.0, [(f0, 1.5 * cmath.exp(0.4j))])
fr = [-0.4, -0.1, 0.05, 0.2, 0.31, 0.45]
want = pseudo([steer(f0, 1.0, 2)], 1.0, 2, fr)
for f, v in zip(fr, want):
    assert abs(v - 1 / (4 * math.sin(math.pi * (f - f0)) ** 2)) < 1e-12 * v, (f, v)
add("one_tone_m2", x, 1.0, fr, 1, 2, want, "m = 2, one tone: 1 / (4 sin^2(pi (f - f0)/fs))")

# one complex tone, longer snapshots
m = 8
add("one_complex_tone", tones(32, 1.0, [(f0, 1.5 * cmath.exp(0.4j))]), 1.0, fr, 1, m,
    pseudo([steer(f0, 1.0, m)], 1.0, m, fr), "one tone: P = I - a aᴴ/m, d = P u1/(1 - 1/m)")

# two complex tones closer than 1/N
parts = [(0.20, 1.0), (0.23, 0.7j)]
m, fr = 10, [0.0, 0.1, 0.15, 0.215, 0.3, -0.2]
add("two_close_tones", tones(24, 1.0, parts), 1.0, fr, 2, m,
    pseudo([steer(f, 1.0, m) for f, _ in parts], 1.0, m, fr),
    "tones 0.03 apart from 24 samples (bin 0.042): span of both steering vectors")

# a real tone is two exponentials, in Hz
m, fr = 6, [0.0, 5.0, 20.0, -30.0, 45.0]
x = [complex(2 * math.cos(2 * math.pi * 0.11 * k + 0.3)) for k in range(40)]
basis = [steer(11.0, 100.0, m), steer(-11.0, 100.0, m)]
add("real_tone", x, 100.0, fr, 2, m, pseudo(basis, 100.0, m, fr),
    "real cosine at 11 Hz, fs 100: span of e(11) and e(-11)")
add("real_tone_fb", x, 100.0, fr, 2, m, pseudo(basis, 100.0, m, fr),
    "forward-backward keeps the span of e(+-11): J conj(a(f)) is a(f) times a phase", fb=True)

# three complex tones at 8 kHz, and the same scaled
parts = [(-1500.0, 0.8), (400.0, 1.0 + 0.5j), (2300.0, -0.6j)]
m, fr = 12, [-3000.0, -1000.0, 0.0, 1000.0, 1900.0, 3500.0]
x = tones(50, 8000.0, parts)
want = pseudo([steer(f, 8000.0, m) for f, _ in parts], 8000.0, m, fr)
add("three_tones", x, 8000.0, fr, 3, m, want, "three complex tones: span of their steering vectors")
add("three_tones_huge", [v * 2.0**600 for v in x], 8000.0, fr, 3, m, want,
    "the same samples times 2^600 (R would overflow unscaled): the value does not depend on scale")
add("three_tones_tiny", [v * 2.0**-600 for v in x], 8000.0, fr, 3, m, want,
    "the same samples times 2^-600 (R would underflow unscaled)")

# one snapshot: forward sees span(x0), forward-backward span(a1, a2)
parts = [(0.1, 1.0), (0.32, 0.5 + 0.5j)]
m, fr = 8, [-0.3, 0.0, 0.2, 0.25, 0.45]
x = tones(m, 1.0, parts)
add("one_snapshot", x, 1.0, fr, 1, m, pseudo([x], 1.0, m, fr),
    "N = m: R = x0 x0^H, noise subspace orthogonal to x0")
add("one_snapshot_fb", x, 1.0, fr, 2, m, pseudo([steer(f, 1.0, m) for f, _ in parts], 1.0, m, fr),
    "N = m, forward-backward: span(x0, J conj x0) = span(a1, a2)", fb=True)

# p = m - 1 leaves one noise vector: d is it divided by its first element
m, fr = 3, [0.05, 0.4]
x = [complex(math.cos(2 * math.pi * 0.2 * k)) for k in range(9)]
add("one_noise_vector", x, 1.0, fr, 2, m,
    pseudo([steer(0.2, 1.0, m), steer(-0.2, 1.0, m)], 1.0, m, fr),
    "m = 3, p = 2: the one noise vector is orthogonal to e(+-0.2)")

# frequencies far above fs reduce exactly, as for MUSIC (ADR 0665)
m = 8
x = tones(20, 1.0, [(0.2, 1.0), (-0.35, 0.5)])
fr = [2.0**30 + 0.15625, -(2.0**40) + 0.03125, 2.0**44 - 0.40625, 1e308]
add("aliased_frequencies", x, 1.0, fr, 2, m,
    pseudo([steer(0.2, 1.0, m), steer(-0.35, 1.0, m)], 1.0, m, [0.15625, 0.03125, -0.40625, 0.0]),
    "f = 2^30 + 5/32, -2^40 + 1/32, 2^44 - 13/32 and 1e308 (an integer) at fs 1: their aliases")

ok = {"samples": [1.0, 0.5, -0.25, 2.0], "sample_rate": 1.0, "frequencies": [0.1],
      "num_signals": 1, "order": 2}
err("order_one", "order must be at least 2", **{**ok, "order": 1})
err("order_past_n", "order must be at most the number of samples", **{**ok, "order": 5})
err("no_signals", "num_signals must be at least 1", **{**ok, "num_signals": 0})
err("signals_fill_order", "num_signals must be below order", **{**ok, "num_signals": 2})
err("all_zero", "samples must not all be 0", **{**ok, "samples": [0.0, 0.0, 0.0]})
err("nan_sample", "samples must be finite", **{**ok, "samples": [1.0, "nan", 0.5]})
err("inf_sample", "samples must be finite", **{**ok, "samples": [1.0, "inf", 0.5]})
err("zero_rate", "sample_rate must be positive", **{**ok, "sample_rate": 0.0})
err("inf_rate", "sample_rate must be finite", **{**ok, "sample_rate": "inf"})
err("no_frequencies", "frequencies must not be empty", **{**ok, "frequencies": []})
err("nan_frequency", "frequencies must be finite", **{**ok, "frequencies": ["nan"]})
err("first_unit_vector_is_signal", "x = (1, 0, 0, 0), m = 4, p = 1: R = diag(1, 0, 0, 0), u1 is "
    "the signal subspace, so no noise vector has first element 1",
    **{**ok, "samples": [1.0, 0.0, 0.0, 0.0], "order": 4})

doc = {
    "schema": 1,
    "suite": "min_norm",
    "description": "Minimum-norm pseudospectrum (conventions: minimum-norm pseudospectrum; ADR 0676).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "min_norm.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/min_norm.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
