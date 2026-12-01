"""Writes vectors/cases/exponential.json, stdlib only.

Exponential amplitudes (conventions: exponential amplitudes; ADR 0679): the complex a_k that
minimize sum_n |x[n] − sum_k a_k e^(2πi r_kn)|², n = 0 … N−1, r_kn = c − round(c), c = q_k n,
q_k = fmod(f_k, fs)/fs. Solved here by the normal equations (Eᴴ E) a = Eᴴ x with a complex
Cholesky factor, a different method from either implementation, on well-conditioned fits.
Closed forms: a noiseless sum of exponentials gives its own amplitudes, and frequencies on DFT
bins k fs/N give the DFT coefficients divided by N, since those columns are orthogonal.

Run from the repo root: python vectors/generators/exponential.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import cmath
import json
import math
import pathlib
import random
import sys

TOL = {"abs": 1e-12, "rel": 1e-9}
cases = []


def column(f, fs, n):
    q = math.fmod(f, fs) / fs
    out = []
    for i in range(n):
        c = q * i
        out.append(cmath.exp(2j * math.pi * (c - round(c))))
    return out


def fit(x, fs, freqs):
    """Least squares by the normal equations and a complex Cholesky factor."""
    n, k = len(x), len(freqs)
    cols = [column(f, fs, n) for f in freqs]
    g = [[sum(cols[i][t].conjugate() * cols[j][t] for t in range(n)) for j in range(k)]
         for i in range(k)]
    b = [sum(cols[i][t].conjugate() * complex(x[t]) for t in range(n)) for i in range(k)]
    low = [[0j] * k for _ in range(k)]
    for j in range(k):
        d = g[j][j].real - sum(abs(low[j][t]) ** 2 for t in range(j))
        assert d > 1e-3 * n, "the fit is not well conditioned"
        low[j][j] = complex(math.sqrt(d))
        for i in range(j + 1, k):
            s = sum(low[i][t] * low[j][t].conjugate() for t in range(j))
            low[i][j] = (g[i][j] - s) / low[j][j]
    y = []
    for i in range(k):
        y.append((b[i] - sum(low[i][t] * y[t] for t in range(i))) / low[i][i])
    a = [0j] * k
    for i in reversed(range(k)):
        s = sum(low[t][i].conjugate() * a[t] for t in range(i + 1, k))
        a[i] = (y[i] - s) / low[i][i].conjugate()
    return a


def enc(x):
    if all(complex(v).imag == 0 for v in x) and all(isinstance(v, float) for v in x):
        return [float(v) for v in x]
    return {"re": [complex(v).real for v in x], "im": [complex(v).imag for v in x]}


def cenc(a):
    return {"re": [v.real for v in a], "im": [v.imag for v in a]}


def add(cid, x, fs, freqs, want, why):
    args = {"samples": enc(x), "sample_rate": fs, "frequencies": freqs}
    cases.append({"id": f"exponential.{cid}", "op": "exponential_amplitudes", "args": args,
                  "expected": cenc(want), "tol": TOL, "source": why})


def err(cid, why, **args):
    cases.append({"id": f"exponential.{cid}", "op": "exponential_amplitudes", "args": args,
                  "error": "invalid_argument", "source": why})


def close(a, b, tol=1e-12):
    assert all(abs(u - v) <= tol * max(1.0, abs(v)) for u, v in zip(a, b)), (a, b)


def synth(n, fs, parts):
    return [sum(a * col[i] for (f, a), col in zip(parts, [column(f, fs, n) for f, _ in parts]))
            for i in range(n)]


# noiseless complex exponentials: their own amplitudes
parts = [(0.1, 1.5 * cmath.exp(0.4j)), (-0.27, 0.5 - 0.25j), (0.33, -2.0j)]
x = synth(40, 1.0, parts)
fr = [f for f, _ in parts]
close(fit(x, 1.0, fr), [a for _, a in parts])
add("noiseless", x, 1.0, fr, [a for _, a in parts],
    "x = sum of three complex exponentials with these amplitudes, no noise: the fit is exact")

# a real cosine at +-f: (A/2) e^(+-i phi)
amp, phi, f0 = 3.0, -0.7, 12.5
x = [amp * math.cos(2 * math.pi * f0 / 100.0 * n + phi) for n in range(50)]
want = [amp / 2 * cmath.exp(1j * phi), amp / 2 * cmath.exp(-1j * phi)]
close(fit(x, 100.0, [f0, -f0]), want, 1e-11)
add("real_cosine", x, 100.0, [f0, -f0], want,
    "3 cos(2 pi 12.5 n/100 - 0.7), fitted at +-12.5 Hz: (3/2) e^(-+0.7 i), by Euler's formula")

# DFT bins: orthogonal columns, so each amplitude is X_k / N
rng = random.Random(1)
n = 16
x = [complex(rng.uniform(-1, 1), rng.uniform(-1, 1)) for _ in range(n)]
bins = [3, -5, 0, 7, 8]
fr = [b * 8000.0 / n for b in bins]
want = [sum(x[t] * cmath.exp(-2j * math.pi * b * t / n) for t in range(n)) / n for b in bins]
close(fit(x, 8000.0, fr), want)
add("dft_bins", x, 8000.0, fr, want,
    "16 random complex samples, frequencies on bins 3, -5, 0, 7, 8 of fs/16: X_k/16, the DFT "
    "coefficients over N, since the columns are orthogonal")

# noisy tones: the normal equations
rng = random.Random(2)
parts = [(0.12, 1.0 + 0.3j), (0.2, -0.6), (-0.4, 0.25j)]
clean = synth(60, 1.0, parts)
x = [v + 0.1 * complex(rng.random() - 0.5, rng.random() - 0.5) for v in clean]
fr = [f for f, _ in parts]
want = fit(x, 1.0, fr)
add("noisy", x, 1.0, fr, want, "three tones and uniform noise, N = 60: Cholesky normal equations")
add("noisy_reversed", x, 1.0, fr[::-1], want[::-1], "the same frequencies reversed: the "
    "amplitudes reversed")
add("noisy_huge", [v * 2.0**500 for v in x], 1.0, fr, [v * 2.0**500 for v in want],
    "the same samples times 2^500: the amplitudes times 2^500")
add("noisy_tiny", [v * 2.0**-560 for v in x], 1.0, fr, [v * 2.0**-560 for v in want],
    "the same samples times 2^-560: the amplitudes times 2^-560")

# real noisy samples in Hz, one frequency
rng = random.Random(3)
x = [math.sin(2 * math.pi * 50.0 * t / 1000.0) + 0.2 * (rng.random() - 0.5) for t in range(30)]
add("real_one_frequency", x, 1000.0, [50.0], fit(x, 1000.0, [50.0]),
    "a real 50 Hz sine and noise at 1 kHz, one frequency: sum conj(e) x / N")

# frequencies far above fs act as their aliases (ADR 0665)
rng = random.Random(4)
x = [complex(rng.uniform(-1, 1), rng.uniform(-1, 1)) for _ in range(12)]
fr = [2.0**30 + 0.15625, -(2.0**40) + 0.03125, 2.0**44 - 0.40625]
add("aliased_frequencies", x, 1.0, fr, fit(x, 1.0, [0.15625, 0.03125, -0.40625]),
    "f = 2^30 + 5/32, -2^40 + 1/32, 2^44 - 13/32 at fs 1: their aliases")

add("one_sample", [2.5], 1.0, [0.3], [2.5 + 0j], "N = 1: the column is (1), a = x[0]")
add("all_zero", [0.0] * 5, 1.0, [0.1, 0.2], [0j, 0j], "all-zero samples: zero amplitudes")

ok = {"samples": [1.0, 0.5, -0.25, 2.0], "sample_rate": 1.0, "frequencies": [0.1, 0.3]}
err("no_frequencies", "frequencies must not be empty", **{**ok, "frequencies": []})
err("nan_frequency", "frequencies must be finite", **{**ok, "frequencies": [0.1, "nan"]})
err("inf_frequency", "frequencies must be finite", **{**ok, "frequencies": ["inf"]})
err("nan_sample", "samples must be finite", **{**ok, "samples": [1.0, "nan", 0.5]})
err("inf_sample", "samples must be finite", **{**ok, "samples": [1.0, "-inf", 0.5]})
err("zero_rate", "sample_rate must be positive", **{**ok, "sample_rate": 0.0})
err("inf_rate", "sample_rate must be finite", **{**ok, "sample_rate": "inf"})
err("too_many_frequencies", "3 frequencies, 2 samples",
    **{**ok, "samples": [1.0, 2.0], "frequencies": [0.1, 0.2, 0.3]})
err("no_samples", "1 frequency, 0 samples", **{**ok, "samples": []})
err("duplicate", "0.1 twice: equal columns", **{**ok, "frequencies": [0.1, 0.3, 0.1]})
err("alias_fs_apart", "0.25 and -0.75 at fs 1: remainders 1 apart, equal columns",
    **{**ok, "frequencies": [0.25, -0.75]})
err("alias_whole_fs", "0 and 3 at fs 1.5: both remainders 0", **{**ok, "sample_rate": 1.5,
                                                                 "frequencies": [0.0, 3.0]})

doc = {
    "schema": 1,
    "suite": "exponential",
    "description": "Exponential amplitudes (conventions: exponential amplitudes; ADR 0679).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "exponential.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/exponential.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
