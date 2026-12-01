"""Writes vectors/cases/capon.json, stdlib only.

Capon (minimum-variance) spectrum (conventions: Capon spectrum; ADR 0678): the value is
1 / (e(f)ᴴ R̂⁻¹ e(f)), R̂ the mean snapshot correlation, R = sum x_n x_nᴴ over the K = N − m + 1
length-m snapshots (plus J conj(R) J with forward-backward) divided by K (or 2K), and
e(f) = (e^(2πi f/fs k)), k < m. R̂ is formed here from the samples and e(f)ᴴ R̂⁻¹ e(f) = |y|²
with L y = e(f), L the complex Cholesky factor of R̂, with no eigensolver. Closed forms checked
below: an impulse in the middle of 2m − 1 samples gives R̂ = I/m and the value 1/m², and
x = (1, 1, 0) with m = 2 gives R = [[2, 1], [1, 1]], R⁻¹ = [[1, −1], [−1, 2]], the value
1 / (2 (3 − 2 cos 2πf)) (forward-backward: 5 / (8 (3 − 2 cos 2πf))).

Run from the repo root: python vectors/generators/capon.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import cmath
import json
import math
import pathlib
import random
import sys

TOL = {"abs": 0, "rel": 1e-9}
cases = []


def mean_correlation(x, m, fb):
    """R̂: the mean of x_n x_nᴴ over the length-m snapshots, with J conj(x_n) too for fb."""
    k = len(x) - m + 1
    r = [[sum(complex(x[n + i]) * complex(x[n + j]).conjugate() for n in range(k))
          for j in range(m)] for i in range(m)]
    if fb:
        r = [[r[i][j] + r[m - 1 - i][m - 1 - j].conjugate() for j in range(m)] for i in range(m)]
        k *= 2
    return [[v / k for v in row] for row in r]


def capon(x, fs, freqs, m, fb=False):
    """1 / |L⁻¹ e(f)|², L the Cholesky factor of R̂."""
    r = mean_correlation(x, m, fb)
    big = max(abs(r[i][i]) for i in range(m))
    low = [[0j] * m for _ in range(m)]
    for j in range(m):
        d = r[j][j].real - sum(abs(low[j][k]) ** 2 for k in range(j))
        assert d > 1e-9 * big, "R̂ is not well conditioned"
        low[j][j] = complex(math.sqrt(d))
        for i in range(j + 1, m):
            s = sum(low[i][k] * low[j][k].conjugate() for k in range(j))
            low[i][j] = (r[i][j] - s) / low[j][j]
    out = []
    for f in freqs:
        e = [cmath.exp(2j * math.pi * (f / fs) * i) for i in range(m)]
        y = []
        for i in range(m):
            y.append((e[i] - sum(low[i][k] * y[k] for k in range(i))) / low[i][i])
        out.append(1 / math.fsum(abs(v) ** 2 for v in y))
    return out


def tones(n, fs, parts, noise, seed):
    rng = random.Random(seed)
    return [sum(a * cmath.exp(2j * math.pi * (f / fs) * k) for f, a in parts)
            + noise * complex(rng.random() - 0.5, rng.random() - 0.5) for k in range(n)]


def enc(x):
    if all(complex(v).imag == 0 for v in x):
        return [complex(v).real for v in x]
    return {"re": [v.real for v in x], "im": [v.imag for v in x]}


def add(cid, x, fs, freqs, m, want, why, fb=False):
    args = {"samples": enc(x), "sample_rate": fs, "frequencies": freqs, "order": m}
    if fb:
        args["forward_backward"] = True
    cases.append({"id": f"capon.{cid}", "op": "capon_spectrum", "args": args,
                  "expected": want, "tol": TOL, "source": why})


def err(cid, why, **args):
    cases.append({"id": f"capon.{cid}", "op": "capon_spectrum", "args": args,
                  "error": "invalid_argument", "source": why})


# an impulse in the middle of 2m - 1 samples: each snapshot holds it once, at its own place
x, fr = [0.0] * 3 + [1.0] + [0.0] * 3, [-0.5, -0.2, 0.0, 0.1, 0.37]
for fb in (False, True):
    want = capon(x, 1.0, fr, 4, fb)
    assert all(abs(v - 1 / 16) < 1e-15 for v in want), want
    add("impulse_fb" if fb else "impulse", x, 1.0, fr, 4, [1 / 16] * len(fr),
        "impulse in the middle of 7 samples, m = 4: R̂ = I/4, value 1/16 at every f", fb)

# m = 2 by hand
x, fr = [1.0, 1.0, 0.0], [-0.4, -0.1, 0.0, 0.2, 0.5]
want = capon(x, 1.0, fr, 2)
for f, v in zip(fr, want):
    assert abs(v - 1 / (2 * (3 - 2 * math.cos(2 * math.pi * f)))) < 1e-15, (f, v)
add("two_by_two", x, 1.0, fr, 2, want,
    "R = [[2, 1], [1, 1]], K = 2: value 1 / (2 (3 - 2 cos 2 pi f)), by hand")
want = capon(x, 1.0, fr, 2, True)
for f, v in zip(fr, want):
    assert abs(v - 5 / (8 * (3 - 2 * math.cos(2 * math.pi * f)))) < 1e-15, (f, v)
add("two_by_two_fb", x, 1.0, fr, 2, want,
    "R + J conj(R) J = [[3, 2], [2, 3]], 2K = 4: value 5 / (8 (3 - 2 cos 2 pi f)), by hand", True)

# one noisy complex tone
fr = [-0.4, -0.1, 0.05, 0.13, 0.2, 0.31, 0.45]
x = tones(32, 1.0, [(0.13, 1.5 * cmath.exp(0.4j))], 0.2, 1)
add("one_tone", x, 1.0, fr, 6, capon(x, 1.0, fr, 6),
    "one complex tone and uniform noise, m = 6: Cholesky solve of R̂")

# two close tones, forward and forward-backward
x = tones(24, 1.0, [(0.20, 1.0), (0.23, 0.7j)], 0.05, 2)
fr = [0.0, 0.1, 0.15, 0.2, 0.215, 0.23, 0.3, -0.2]
add("two_close_tones", x, 1.0, fr, 10, capon(x, 1.0, fr, 10),
    "tones 0.03 apart from 24 samples, m = 10: Cholesky solve of R̂")
add("two_close_tones_fb", x, 1.0, fr, 10, capon(x, 1.0, fr, 10, True),
    "the same with forward-backward", True)

# a real tone in Hz
rng = random.Random(3)
x = [2 * math.cos(2 * math.pi * 0.11 * k + 0.3) + 0.3 * (rng.random() - 0.5) for k in range(40)]
fr = [0.0, 5.0, 11.0, 20.0, -30.0, 45.0, 50.0]
add("real_tone", x, 100.0, fr, 6, capon(x, 100.0, fr, 6),
    "real cosine at 11 Hz and noise, fs 100, m = 6: Cholesky solve of R̂")
add("real_tone_fb", x, 100.0, fr, 6, capon(x, 100.0, fr, 6, True),
    "the same with forward-backward", True)

# three tones at 8 kHz, and the same scaled: the value scales with the square of the samples
x = tones(50, 8000.0, [(-1500.0, 0.8), (400.0, 1.0 + 0.5j), (2300.0, -0.6j)], 0.1, 4)
fr = [-3000.0, -1500.0, -1000.0, 0.0, 400.0, 1000.0, 1900.0, 3500.0]
want = capon(x, 8000.0, fr, 12)
add("three_tones", x, 8000.0, fr, 12, want, "three complex tones and noise, m = 12: Cholesky")
add("three_tones_huge", [v * 2.0**300 for v in x], 8000.0, fr, 12, [v * 2.0**600 for v in want],
    "the same samples times 2^300: the values times 2^600")
add("three_tones_tiny", [v * 2.0**-300 for v in x], 8000.0, fr, 12, [v * 2.0**-600 for v in want],
    "the same samples times 2^-300: the values times 2^-600")
add("three_tones_overflow", [v * 2.0**520 for v in x], 8000.0, fr, 12, ["inf"] * len(fr),
    "the same samples times 2^520: every value, 2^1040 times the smallest one above ("
    + f"{min(want):.3g}" + "), overflows to +inf")
assert min(want) > 2.0**-15

# a subnormal smallest eigenvalue: 1/lambda overflows, lambda_min/lambda does not
add("subnormal_eigenvalue", [1.0, 0.0, 2.0**-530], 1.0, [-0.3, 0.0, 0.25, 0.5], 2,
    [2.0**-1061] * 4, "snapshots (1, 0) and (0, 2^-530), K = 2: R̂ = diag(1, 2^-1060)/2, "
    "e^H R̂^-1 e = 2 (1 + 2^1060), value 2^-1061 to within 2^-1060 relative, at every f")

# frequencies far above fs reduce exactly, as for MUSIC (ADR 0665)
x = tones(20, 1.0, [(0.2, 1.0), (-0.35, 0.5)], 0.1, 5)
fr = [2.0**30 + 0.15625, -(2.0**40) + 0.03125, 2.0**44 - 0.40625, 1e308]
add("aliased_frequencies", x, 1.0, fr, 8, capon(x, 1.0, [0.15625, 0.03125, -0.40625, 0.0], 8),
    "f = 2^30 + 5/32, -2^40 + 1/32, 2^44 - 13/32 and 1e308 (an integer) at fs 1: their aliases")

ok = {"samples": [1.0, 0.5, -0.25, 2.0], "sample_rate": 1.0, "frequencies": [0.1], "order": 2}
err("order_one", "order must be at least 2", **{**ok, "order": 1})
err("order_past_n", "order must be at most the number of samples", **{**ok, "order": 5})
err("all_zero", "samples must not all be 0", **{**ok, "samples": [0.0, 0.0, 0.0]})
err("nan_sample", "samples must be finite", **{**ok, "samples": [1.0, "nan", 0.5]})
err("inf_sample", "samples must be finite", **{**ok, "samples": [1.0, "inf", 0.5]})
err("zero_rate", "sample_rate must be positive", **{**ok, "sample_rate": 0.0})
err("inf_rate", "sample_rate must be finite", **{**ok, "sample_rate": "inf"})
err("no_frequencies", "frequencies must not be empty", **{**ok, "frequencies": []})
err("nan_frequency", "frequencies must be finite", **{**ok, "frequencies": ["nan"]})
err("too_few_snapshots", "N = 4, m = 3: K = 2 snapshots, fewer than m", **{**ok, "order": 3})
err("too_few_snapshots_fb", "N = 4, m = 4, forward-backward: 2K = 2 snapshots, fewer than m",
    **{**ok, "order": 4, "forward_backward": True})
err("singular", "x = (1, 0, 0, 0, 0), m = 2: R = diag(1, 0), smallest eigenvalue 0",
    **{**ok, "samples": [1.0, 0.0, 0.0, 0.0, 0.0]})
err("singular_fb", "x = (1, 0, 0, 0, 0), m = 3, forward-backward: R = diag(1, 0, 1)",
    **{**ok, "samples": [1.0, 0.0, 0.0, 0.0, 0.0], "order": 3, "forward_backward": True})

doc = {
    "schema": 1,
    "suite": "capon",
    "description": "Capon (minimum-variance) spectrum (conventions: Capon spectrum; ADR 0678).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "capon.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/capon.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
