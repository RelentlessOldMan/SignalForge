"""Writes vectors/cases/eigenvector.json, stdlib only.

Eigenvector-method pseudospectrum (conventions: eigenvector pseudospectrum; ADR 0677): the value
is 1 / sum_k |e(f)ᴴ v_k|² / λ_k over the m − p smallest eigenvalues λ_k of R = sum x_n x_nᴴ and
their unit eigenvectors v_k, in sample units squared. R is formed here from the samples, and its
eigenpairs come from cyclic Jacobi rotations on the real symmetric 2m x 2m matrix
[[Re R, −Im R], [Im R, Re R]], whose eigenvalues are R's, each twice, and whose eigenvectors for
each pair span the embedding [Re v; Im v] of R's eigenvector and of i times it. So
Q = sum v_k v_kᴴ / λ_k embeds as the same sum over the 2(m − p) smallest pairs, and
e(f)ᴴ Q e(f) = wᵀ embed(Q) w with w = [Re e; Im e]. With m = 2 and x = (1, 1, 0),
R = [[2, 1], [1, 1]], λ = (3 ± √5)/2 and v ∝ (1, λ − 2), checked below.

Run from the repo root: python vectors/generators/eigenvector.py [--check]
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


def jacobi(a):
    """Eigenvalues and unit eigenvectors of the symmetric matrix a, by cyclic Jacobi."""
    n = len(a)
    a = [row[:] for row in a]
    v = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    for _ in range(100):
        off = math.fsum(a[i][j] ** 2 for i in range(n) for j in range(n) if i != j)
        if off < 1e-36 * math.fsum(a[i][i] ** 2 for i in range(n)):
            break
        for p in range(n - 1):
            for q in range(p + 1, n):
                if a[p][q] == 0.0:
                    continue
                theta = (a[q][q] - a[p][p]) / (2 * a[p][q])
                t = math.copysign(1.0, theta) / (abs(theta) + math.sqrt(theta * theta + 1))
                c = 1 / math.sqrt(t * t + 1)
                s = t * c
                for k in range(n):
                    akp, akq = a[k][p], a[k][q]
                    a[k][p], a[k][q] = c * akp - s * akq, s * akp + c * akq
                for k in range(n):
                    apk, aqk = a[p][k], a[q][k]
                    a[p][k], a[q][k] = c * apk - s * aqk, s * apk + c * aqk
                for k in range(n):
                    vkp, vkq = v[k][p], v[k][q]
                    v[k][p], v[k][q] = c * vkp - s * vkq, s * vkp + c * vkq
    return [a[i][i] for i in range(n)], [[v[k][i] for k in range(n)] for i in range(n)]


def correlation(x, m, fb):
    """R = sum x_n x_nᴴ over the length-m snapshots, plus J conj(R) J for forward-backward."""
    r = [[sum(complex(x[n + i]) * complex(x[n + j]).conjugate() for n in range(len(x) - m + 1))
          for j in range(m)] for i in range(m)]
    if fb:
        r = [[r[i][j] + r[m - 1 - i][m - 1 - j].conjugate() for j in range(m)] for i in range(m)]
    return r


def pseudo(x, fs, freqs, p, m, fb=False):
    """1 / e(f)ᴴ Q e(f), Q = sum over the noise eigenpairs of v vᴴ / λ, by the real embedding."""
    r = correlation(x, m, fb)
    big = [[r[i][j].real for j in range(m)] + [-r[i][j].imag for j in range(m)] for i in range(m)]
    big += [[r[i][j].imag for j in range(m)] + [r[i][j].real for j in range(m)] for i in range(m)]
    lam, vec = jacobi(big)
    order = sorted(range(2 * m), key=lambda k: lam[k])
    noise = order[: 2 * (m - p)]
    # the boundary falls between distinct pairs: R's p-th and (p+1)-th eigenvalues differ
    assert lam[order[2 * (m - p)]] - lam[noise[-1]] > 1e-6 * lam[order[-1]]
    assert lam[noise[0]] > 1e-9 * lam[order[-1]]
    out = []
    for f in freqs:
        e = [cmath.exp(2j * math.pi * (f / fs) * i) for i in range(m)]
        w = [z.real for z in e] + [z.imag for z in e]
        out.append(1 / math.fsum(sum(a * b for a, b in zip(w, vec[k])) ** 2 / lam[k]
                                 for k in noise))
    return out


def tones(n, fs, parts, noise, seed):
    rng = random.Random(seed)
    return [sum(a * cmath.exp(2j * math.pi * (f / fs) * k) for f, a in parts)
            + noise * complex(rng.random() - 0.5, rng.random() - 0.5) for k in range(n)]


def enc(x):
    if all(complex(v).imag == 0 for v in x):
        return [complex(v).real for v in x]
    return {"re": [v.real for v in x], "im": [v.imag for v in x]}


def add(cid, x, fs, freqs, p, m, want, why, fb=False):
    args = {"samples": enc(x), "sample_rate": fs, "frequencies": freqs, "num_signals": p,
            "order": m}
    if fb:
        args["forward_backward"] = True
    cases.append({"id": f"eigenvector.{cid}", "op": "eigenvector_pseudospectrum", "args": args,
                  "expected": want, "tol": TOL, "source": why})


def err(cid, why, **args):
    cases.append({"id": f"eigenvector.{cid}", "op": "eigenvector_pseudospectrum", "args": args,
                  "error": "invalid_argument", "source": why})


# m = 2: the closed form
x, fr = [1.0, 1.0, 0.0], [-0.4, -0.1, 0.0, 0.2, 0.5]
low = (3 - math.sqrt(5)) / 2
want = pseudo(x, 1.0, fr, 1, 2)
for f, v in zip(fr, want):
    d = low - 2
    closed = low * (1 + d * d) / abs(1 + d * cmath.exp(-2j * math.pi * f)) ** 2
    assert abs(v - closed) < 1e-12 * v, (f, v, closed)
add("two_by_two", x, 1.0, fr, 1, 2, want,
    "R = [[2, 1], [1, 1]]: lambda = (3 - sqrt 5)/2, v = (1, lambda - 2)/norm, "
    "value lambda (1 + (lambda - 2)^2) / |1 + (lambda - 2) e^(-2 pi i f)|^2")
fr = [-0.4, -0.1, 0.2, 0.5]
want = pseudo(x, 1.0, fr, 1, 2, fb=True)
for f, v in zip(fr, want):
    assert abs(v - 1 / (1 - math.cos(2 * math.pi * f))) < 1e-12 * v, (f, v)
add("two_by_two_fb", x, 1.0, fr, 1, 2, want,
    "R = [[3, 2], [2, 3]]: lambda = 1, v = (1, -1)/sqrt 2, value 1 / (1 - cos(2 pi f))", fb=True)

# one noisy complex tone
fr = [-0.4, -0.1, 0.05, 0.13, 0.2, 0.31, 0.45]
x = tones(32, 1.0, [(0.13, 1.5 * cmath.exp(0.4j))], 0.2, 1)
add("one_tone", x, 1.0, fr, 1, 6, pseudo(x, 1.0, fr, 1, 6),
    "one complex tone and uniform noise, m = 6: Jacobi eigenpairs of R")

# two close tones, forward and forward-backward
x = tones(24, 1.0, [(0.20, 1.0), (0.23, 0.7j)], 0.05, 2)
fr = [0.0, 0.1, 0.15, 0.2, 0.215, 0.23, 0.3, -0.2]
add("two_close_tones", x, 1.0, fr, 2, 10, pseudo(x, 1.0, fr, 2, 10),
    "tones 0.03 apart from 24 samples (bin 0.042), m = 10: Jacobi eigenpairs of R")
add("two_close_tones_fb", x, 1.0, fr, 2, 10, pseudo(x, 1.0, fr, 2, 10, fb=True),
    "the same with forward-backward: Jacobi eigenpairs of R + J conj(R) J", fb=True)

# a real tone in Hz
rng = random.Random(3)
x = [2 * math.cos(2 * math.pi * 0.11 * k + 0.3) + 0.3 * (rng.random() - 0.5) for k in range(40)]
fr = [0.0, 5.0, 11.0, 20.0, -30.0, 45.0, 50.0]
add("real_tone", x, 100.0, fr, 2, 6, pseudo(x, 100.0, fr, 2, 6),
    "real cosine at 11 Hz and noise, fs 100, m = 6: Jacobi eigenpairs of R")
add("real_tone_fb", x, 100.0, fr, 2, 6, pseudo(x, 100.0, fr, 2, 6, fb=True),
    "the same with forward-backward", fb=True)

# three tones at 8 kHz, and the same scaled: the value scales with the square of the samples
x = tones(50, 8000.0, [(-1500.0, 0.8), (400.0, 1.0 + 0.5j), (2300.0, -0.6j)], 0.1, 4)
fr = [-3000.0, -1500.0, -1000.0, 0.0, 400.0, 1000.0, 1900.0, 3500.0]
want = pseudo(x, 8000.0, fr, 3, 12)
add("three_tones", x, 8000.0, fr, 3, 12, want, "three complex tones and noise, m = 12: Jacobi")
add("three_tones_huge", [v * 2.0**300 for v in x], 8000.0, fr, 3, 12, [v * 2.0**600 for v in want],
    "the same samples times 2^300: the values times 2^600 (R itself would hold 2^600 too, but "
    "the computation scales first)")
add("three_tones_tiny", [v * 2.0**-300 for v in x], 8000.0, fr, 3, 12,
    [v * 2.0**-600 for v in want], "the same samples times 2^-300: the values times 2^-600")
add("three_tones_overflow", [v * 2.0**520 for v in x], 8000.0, fr, 3, 12, ["inf"] * len(fr),
    "the same samples times 2^520: every value, at least about 2^1040 times the smallest one "
    "above (" + f"{min(want):.3g}" + "), overflows to +inf")
assert min(want) > 2.0**-15  # times 2^1040 is past 2^1025

# a subnormal noise eigenvalue: 1/lambda overflows, lambda_min/lambda does not
add("subnormal_eigenvalue", [1.0, 0.0, 2.0**-530], 1.0, [-0.3, 0.0, 0.25, 0.5], 1, 2,
    [2.0**-1060] * 4, "snapshots (1, 0) and (0, 2^-530): R = diag(1, 2^-1060), noise vector "
    "(0, 1) with |e^H v| = 1, value 2^-1060 at every f")

# frequencies far above fs reduce exactly, as for MUSIC (ADR 0665)
x = tones(20, 1.0, [(0.2, 1.0), (-0.35, 0.5)], 0.1, 5)
fr = [2.0**30 + 0.15625, -(2.0**40) + 0.03125, 2.0**44 - 0.40625, 1e308]
add("aliased_frequencies", x, 1.0, fr, 2, 8, pseudo(x, 1.0, [0.15625, 0.03125, -0.40625, 0.0], 2, 8),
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
err("zero_noise_eigenvalue", "x = (1, 0, 0, 0, 0), m = 3, p = 1: R = diag(1, 0, 0), the noise "
    "eigenvalues are 0", **{**ok, "samples": [1.0, 0.0, 0.0, 0.0, 0.0], "order": 3})
err("zero_noise_eigenvalue_fb", "the same with forward-backward, p = 2: R = diag(1, 0, 1), the "
    "noise eigenvalue is 0", **{**ok, "samples": [1.0, 0.0, 0.0, 0.0, 0.0], "order": 3,
                                 "num_signals": 2, "forward_backward": True})

doc = {
    "schema": 1,
    "suite": "eigenvector",
    "description": "Eigenvector-method pseudospectrum (conventions: eigenvector pseudospectrum; "
    "ADR 0677).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "eigenvector.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/eigenvector.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
