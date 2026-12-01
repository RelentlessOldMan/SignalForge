"""Writes vectors/cases/music.json, stdlib only.

MUSIC pseudospectrum (conventions: MUSIC pseudospectrum; ADR 0664). For noise-free tones the
range of R is the span of their steering vectors a_j (the snapshot matrix is A·C with C of rank
p), so the noise projector is I − A (AᴴA)⁻¹ Aᴴ and P(f) = 1 / (m − bᴴ G⁻¹ b), b = Aᴴ e(f),
G = AᴴA, solved here by Gaussian elimination. One tone is cross-checked against the Dirichlet
form 1 / (m − sin²(πmΔ)/(m sin²(πΔ))), Δ = (f − f0)/fs. With one snapshot x0 the range is
span(x0) forward and span(x0, J x̄0) = span(a_1, a_2) forward-backward.

Run from the repo root: python vectors/generators/music.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import cmath
import fractions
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
    """P(f) for the noise subspace orthogonal to span(basis)."""
    g = [[dot(u, v) for v in basis] for u in basis]
    out = []
    for f in freqs:
        e = steer(f, fs, m)
        b = [dot(u, e) for u in basis]
        s = dot(b, solve(g, b)).real
        out.append(1 / (m - s))
    return out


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
    cases.append({"id": f"music.{cid}", "op": "music_pseudospectrum", "args": args,
                  "expected": want, "tol": TOL, "source": why})


def err(cid, why, **args):
    cases.append({"id": f"music.{cid}", "op": "music_pseudospectrum", "args": args,
                  "error": "invalid_argument", "source": why})


# one complex tone
f0, m = 0.13, 8
x = tones(32, 1.0, [(f0, 1.5 * cmath.exp(0.4j))])
fr = [-0.4, -0.1, 0.05, 0.2, 0.31, 0.45]
want = pseudo([steer(f0, 1.0, m)], 1.0, m, fr)
for f, v in zip(fr, want):
    d = f - f0
    dir2 = math.sin(math.pi * m * d) ** 2 / math.sin(math.pi * d) ** 2
    assert abs(v - 1 / (m - dir2 / m)) < 1e-12 * v, (f, v)
add("one_complex_tone", x, 1.0, fr, 1, m, want,
    "one tone: 1 / (m - |D_m(f - f0)|^2 / m), D the Dirichlet sum")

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

# three complex tones at 8 kHz
parts = [(-1500.0, 0.8), (400.0, 1.0 + 0.5j), (2300.0, -0.6j)]
m, fr = 12, [-3000.0, -1000.0, 0.0, 1000.0, 1900.0, 3500.0]
x = tones(50, 8000.0, parts)
want = pseudo([steer(f, 8000.0, m) for f, _ in parts], 8000.0, m, fr)
add("three_tones", x, 8000.0, fr, 3, m, want, "three complex tones: span of their steering vectors")
add("three_tones_huge", [v * 2.0**600 for v in x], 8000.0, fr, 3, m, want,
    "the same samples times 2^600 (R would overflow unscaled): P does not depend on scale")
add("three_tones_tiny", [v * 2.0**-600 for v in x], 8000.0, fr, 3, m, want,
    "the same samples times 2^-600 (R would underflow unscaled)")

# one snapshot: forward sees span(x0), forward-backward span(a1, a2)
parts = [(0.1, 1.0), (0.32, 0.5 + 0.5j)]
m, fr = 8, [-0.3, 0.0, 0.2, 0.25, 0.45]
x = tones(m, 1.0, parts)
add("one_snapshot", x, 1.0, fr, 1, m, pseudo([x], 1.0, m, fr),
    "N = m: R = x0 x0^H, noise subspace orthogonal to x0")
add("one_snapshot_fb", x, 1.0, fr, 2, m, pseudo([steer(f, 1.0, m) for f, _ in parts], 1.0, m, fr),
    "N = m, forward-backward: span(x0, J conj x0) = span(a1, a2), both tones recovered", fb=True)

# p = m - 1 leaves one noise vector; real samples given as reals
m, fr = 3, [0.05, 0.4]
x = [complex(math.cos(2 * math.pi * 0.2 * k)) for k in range(9)]
add("one_noise_vector", x, 1.0, fr, 2, m,
    pseudo([steer(0.2, 1.0, m), steer(-0.2, 1.0, m)], 1.0, m, fr),
    "m = 3, p = 2: the one noise vector is orthogonal to e(+-0.2)")

# frequencies far above fs: (f/fs)·i is exact (f has at most 45 significant bits, i < 8), and the
# phase reduced to c − round(c) gives the value at the alias; 2πc unreduced would be off by ~1e-5
m = 8
x = tones(20, 1.0, [(0.2, 1.0), (-0.35, 0.5)])
fr = [2.0**30 + 0.15625, -(2.0**40) + 0.03125, 2.0**44 - 0.40625]
add("aliased_frequencies", x, 1.0, fr, 2, m,
    pseudo([steer(0.2, 1.0, m), steer(-0.35, 1.0, m)], 1.0, m, [0.15625, 0.03125, -0.40625]),
    "f = 2^30 + 5/32, -2^40 + 1/32, 2^44 - 13/32 at fs 1: the values at their aliases")

# f/fs reduced exactly (ADR 0665): f/fs = 1e308 is an integer, so P = P(0), though (f/fs)·i
# overflows for i >= 2; f / fs = 2^2000 / 3 overflows, and its fractional part is exactly 1/3
# (4^1000 = 1 mod 3), so P = P(1/3) at the normalized rate; expected from exact rationals
m = 5
x = tones(16, 1.0, [(0.27, 1.0), (-0.1, 0.6j)])
basis = [steer(0.27, 1.0, m), steer(-0.1, 1.0, m)]
fs = 3 * 2.0**-1000
q = fractions.Fraction(2.0**1000) / fractions.Fraction(fs)
assert q - math.floor(q) == fractions.Fraction(1, 3)
add("ratio_past_the_doubles", x, fs, [2.0**1000, -(2.0**1000), 0.0], 2, m,
    pseudo(basis, 1.0, m, [1 / 3, -1 / 3, 0.0]),
    "f/fs = +-2^2000/3: fractional part +-1/3 exactly; 0 for comparison")
add("ratio_near_the_largest_double", x, 1.0, [1e308, -1.7e308], 2, m,
    pseudo(basis, 1.0, m, [0.0, 0.0]),
    "f/fs = 1e308 and -1.7e308 are integers: every phase is a whole turn, P = P(0)")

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

doc = {
    "schema": 1,
    "suite": "music",
    "description": "MUSIC pseudospectrum (conventions: MUSIC pseudospectrum; ADR 0664).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "music.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/music.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
