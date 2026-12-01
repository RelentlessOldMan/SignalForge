"""Writes vectors/cases/root_music.json, stdlib only.

Root-MUSIC frequencies (conventions: root-MUSIC frequencies; ADR 0674). For p noise-free complex
exponentials z_k^n, z_k = rho_k e^(2 pi i nu_k), with distinct nu_k and at least p snapshots, the
signal subspace is the span of the vectors a_k = (1, z_k, ..., z_k^(m-1)) and the noise subspace
is orthogonal to each, so the denominator polynomial D(z) = a(1/z)^T E E^H a(z) is 0 at every
z_k (and at 1/conj(z_k)); an undamped z_k is a double root on the unit circle. The angle of z_k
is 2 pi nu_k, so the frequencies are exactly nu_k * fs, with -fs/2 reported as fs/2. A real
cosine is two exponentials, at -f and f. With one snapshot x0 the forward-backward subspace is
span(x0, J conj(x0)) = span(a_1, a_2) for two undamped tones. The expected values are the
frequencies the samples were built from (the records of esprit.py without its graded ones, whose
dampings to 2^-39 put the roots far inside the circle).

Run from the repo root: python vectors/generators/root_music.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import cmath
import json
import math
import pathlib
import sys

TOL = {"abs": 1e-8, "rel": 1e-10}
cases = []


def exps(n, fs, parts):
    """x[k] = sum of a * rho^k e^(2 pi i (f/fs) k) over the parts (f, a, rho)."""
    return [sum(a * rho**k * cmath.exp(2j * math.pi * (f / fs) * k) for f, a, rho in parts)
            for k in range(n)]


def enc(x):
    if all(v.imag == 0 for v in x):
        return [v.real for v in x]
    return {"re": [v.real for v in x], "im": [v.imag for v in x]}


def add(cid, x, fs, p, m, want, why, fb=False):
    args = {"samples": enc(x), "sample_rate": fs, "num_signals": p, "order": m}
    if fb:
        args["forward_backward"] = True
    cases.append({"id": f"root_music.{cid}", "op": "root_music_frequencies", "args": args,
                  "expected": sorted(want), "tol": TOL, "source": why})


def err(cid, why, **args):
    cases.append({"id": f"root_music.{cid}", "op": "root_music_frequencies", "args": args,
                  "error": "invalid_argument", "source": why})


add("one_complex", exps(12, 1000.0, [(123.4, 1.5 * cmath.exp(0.4j), 1.0)]), 1000.0, 1, 4,
    [123.4], "one complex exponential at 123.4 Hz: the double root z, its angle is 2 pi 123.4/1000")
add("two_complex", exps(16, 1000.0, [(310.0, 1.0, 1.0), (-200.0, 0.3 * cmath.exp(1j), 1.0)]),
    1000.0, 2, 6, [-200.0, 310.0],
    "two exponentials at 310 and -200 Hz, given in that order: ascending output")
add("real_cosine",
    [complex(math.cos(2 * math.pi * 50 * k / 400 + 0.3)) for k in range(16)], 400.0, 2, 4,
    [-50.0, 50.0], "a real cosine is exponentials at -50 and 50 Hz")
three = [(-0.31, 1.0, 1.0), (0.05, 0.7 * cmath.exp(2j), 1.0), (0.22, 1.2 * cmath.exp(-1j), 1.0)]
add("three_forward_backward", exps(20, 1.0, three), 1.0, 3, 8, [-0.31, 0.05, 0.22],
    "three undamped exponentials, forward-backward: the subspace is unchanged", fb=True)
add("three_forward", exps(20, 1.0, three), 1.0, 3, 8, [-0.31, 0.05, 0.22],
    "the same three exponentials without forward-backward")
add("damped", exps(12, 1.0, [(0.17, 1.0, 0.9)]), 1.0, 1, 5, [0.17],
    "z = 0.9 e^(2 pi i 0.17): the angle is the frequency whatever the damping")
add("damped_pair", exps(14, 2.0, [(0.3, 1.0, 0.95), (-0.7, 0.5j, 1.02)]), 2.0, 2, 6,
    [-0.7, 0.3], "damped and growing exponentials at 0.3 and -0.7 Hz, fs = 2")
add("order_one_past_signals", exps(8, 1.0, [(0.1, 1.0, 1.0), (0.4, 0.8j, 1.0)]), 1.0, 2, 3,
    [0.1, 0.4], "m = p + 1: the polynomial has degree 4")
add("one_snapshot_forward_backward",
    exps(8, 1.0, [(0.1, 1.0, 1.0), (0.27, 0.6 * cmath.exp(0.5j), 1.0)]), 1.0, 2, 8,
    [0.1, 0.27], "one snapshot: forward-backward spans both tones (coherent sources)", fb=True)
big = [v * 2.0**1000 for v in exps(16, 1000.0, [(310.0, 1.0, 1.0), (-200.0, 0.3j, 1.0)])]
add("scale_large", big, 1000.0, 2, 6, [-200.0, 310.0],
    "samples near 2^1000: R would overflow unscaled; the frequencies do not depend on scale")
small = [v * 2.0**-1000 for v in exps(16, 1000.0, [(310.0, 1.0, 1.0), (-200.0, 0.3j, 1.0)])]
add("scale_small", small, 1000.0, 2, 6, [-200.0, 310.0],
    "samples near 2^-1000: R would underflow unscaled")
add("nyquist_real", [0.7 * (-1) ** k for k in range(10)], 8.0, 1, 3, [4.0],
    "x = 0.7 (-1)^n: the root is -1, angle pi; -fs/2 is reported as fs/2")
add("nyquist_complex", [(0.5 - 0.2j) * (-1) ** k for k in range(10)], 8.0, 1, 4, [4.0],
    "complex x = c (-1)^n: the root is -1, reported as fs/2")
add("nyquist_with_tone",
    [complex(math.cos(2 * math.pi * k / 8 + 0.4) + 0.5 * (-1) ** k) for k in range(16)], 8.0, 3, 6,
    [-1.0, 1.0, 4.0], "real cosine at 1 Hz plus a Nyquist term, p = 3: -1, 1 and fs/2")
for f1, c, n, m in [(0.13, 0.3, 17, 4), (0.13, 2.0, 14, 4), (0.2, 0.3, 11, 6), (0.1, 0.5, 17, 7),
                    (0.13, 0.3, 17, 11), (0.2, 0.3, 14, 5)]:
    add(f"real_nyquist_{n}_{m}_{c}",
        [math.cos(2 * math.pi * f1 * k + 0.4) + c * (-1) ** k for k in range(n)], 8.0, 3, m,
        [-8 * f1, 8 * f1, 4.0],
        f"real cos(2 pi {f1} n + 0.4) + {c} (-1)^n at fs = 8, p = 3: +-{8 * f1:g} Hz and a real "
        "the root is -1 (real samples: within rounding of the real axis is real), fs/2")
for c, n, m in [(0.5, 18, 7), (0.25, 10, 3)]:
    add(f"nyquist_real_{n}_{m}", [c * (-1) ** k for k in range(n)], 8.0, 1, m, [4.0],
        f"x = {c} (-1)^n, m = {m}: the double root at -1 splits; its bisector can land within "
        "rounding below the real axis (angle -pi), and real samples take it as real: fs/2")
for c, n, m, f1 in [(0.3, 7, 4, 0.13), (1.0, 14, 6, 0.2), (2.0, 18, 10, 0.1), (1.0, 19, 16, 0.2)]:
    add(f"real_nyquist_split_{n}_{m}",
        [math.cos(2 * math.pi * f1 * k + 0.4) + c * (-1) ** k for k in range(n)], 8.0, 3, m,
        [-8 * f1, 8 * f1, 4.0],
        f"real cos(2 pi {f1} n + 0.4) + {c} (-1)^n at fs = 8, p = 3: +-{8 * f1:g} Hz and fs/2, "
        "the Nyquist root within rounding of the real axis taken as real")
EPS = 2.0**-60
add("just_below_nyquist",
    [(-1) ** k * cmath.exp(2j * math.pi * EPS * k) for k in range(10)], 8.0, 1, 3, [4.0],
    "nu = -1/2 + 2^-60: f = -4 + 8 * 2^-60 is -fs/2 to double precision (the angle of "
    "the root is -e^(2 pi i 2^-60) rounds to -pi), reported as fs/2")
ok = {"samples": [1.0, 0.5, -0.25, 0.75], "sample_rate": 1.0, "num_signals": 1, "order": 2}
err("order_one", "order must be at least 2", **{**ok, "order": 1})
err("order_past_n", "order must be at most the number of samples", **{**ok, "order": 5})
err("no_signals", "num_signals must be at least 1", **{**ok, "num_signals": 0})
err("signals_fill_order", "num_signals must be below order", **{**ok, "num_signals": 2})
err("all_zero", "samples must not all be 0", **{**ok, "samples": [0.0, 0.0, 0.0]})
err("nan_sample", "samples must be finite", **{**ok, "samples": [1.0, "nan", 0.5]})
err("inf_sample", "samples must be finite", **{**ok, "samples": [1.0, "inf", 0.5]})
err("zero_rate", "sample_rate must be positive", **{**ok, "sample_rate": 0.0})
err("negative_rate", "sample_rate must be positive", **{**ok, "sample_rate": -1.0})
err("inf_rate", "sample_rate must be finite", **{**ok, "sample_rate": "inf"})

doc = {
    "schema": 1,
    "suite": "root_music",
    "description": "Root-MUSIC frequencies (conventions: root-MUSIC frequencies; ADR 0674).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "root_music.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/root_music.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
