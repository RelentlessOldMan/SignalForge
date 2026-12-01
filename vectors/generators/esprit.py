"""Writes vectors/cases/esprit.json, stdlib only.

ESPRIT frequencies (conventions: ESPRIT frequencies; ADRs 0670 and 0675). For p noise-free complex
exponentials z_k^n, z_k = rho_k e^(2 pi i nu_k), with distinct nu_k and at least p snapshots, the
signal subspace is the span of the vectors a_k = (1, z_k, ..., z_k^(m-1)); their last m - 1 rows
are their first m - 1 rows times z_k, so Phi is similar to diag(z_k) and the frequencies are
exactly nu_k * fs, with -fs/2 reported as fs/2; for real samples a real
lambda gives exactly 0 or fs/2.
A real cosine is two exponentials, at -f and f. With one snapshot x0 the
forward-backward subspace is span(x0, J conj(x0)) = span(a_1, a_2) for two undamped tones. The
expected values are the frequencies the samples were built from.

Run from the repo root: python vectors/generators/esprit.py [--check]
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
    cases.append({"id": f"esprit.{cid}", "op": "esprit_frequencies", "args": args,
                  "expected": sorted(want), "tol": TOL, "source": why})


def err(cid, why, **args):
    cases.append({"id": f"esprit.{cid}", "op": "esprit_frequencies", "args": args,
                  "error": "invalid_argument", "source": why})


add("one_complex", exps(12, 1000.0, [(123.4, 1.5 * cmath.exp(0.4j), 1.0)]), 1000.0, 1, 4,
    [123.4], "one complex exponential at 123.4 Hz: Phi = z, its angle is 2 pi 123.4/1000")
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
    [0.1, 0.4], "m = p + 1: E1 is square")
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
    "x = 0.7 (-1)^n: lambda = -1, angle pi; -fs/2 is reported as fs/2")
add("nyquist_complex", [(0.5 - 0.2j) * (-1) ** k for k in range(10)], 8.0, 1, 4, [4.0],
    "complex x = c (-1)^n: lambda = -1, reported as fs/2")
add("nyquist_with_tone",
    [complex(math.cos(2 * math.pi * k / 8 + 0.4) + 0.5 * (-1) ** k) for k in range(16)], 8.0, 3, 6,
    [-1.0, 1.0, 4.0], "real cosine at 1 Hz plus a Nyquist term, p = 3: -1, 1 and fs/2")
for f1, c, n, m in [(0.13, 0.3, 17, 4), (0.13, 2.0, 14, 4), (0.2, 0.3, 11, 6), (0.1, 0.5, 17, 7),
                    (0.13, 0.3, 17, 11), (0.2, 0.3, 14, 5)]:
    add(f"real_nyquist_{n}_{m}_{c}",
        [math.cos(2 * math.pi * f1 * k + 0.4) + c * (-1) ** k for k in range(n)], 8.0, 3, m,
        [-8 * f1, 8 * f1, 4.0],
        f"real cos(2 pi {f1} n + 0.4) + {c} (-1)^n at fs = 8, p = 3: +-{8 * f1:g} Hz and a real "
        "lambda = -1 (real samples: within rounding of the real axis is real), fs/2")
EPS = 2.0**-60
add("just_below_nyquist",
    [(-1) ** k * cmath.exp(2j * math.pi * EPS * k) for k in range(10)], 8.0, 1, 3, [4.0],
    "nu = -1/2 + 2^-60: f = -4 + 8 * 2^-60 is -fs/2 to double precision (the angle of "
    "lambda = -e^(2 pi i 2^-60) rounds to -pi), reported as fs/2")
graded = [  # widely spread dampings and amplitudes: Phi is badly graded and must be balanced
    ("graded_three", 21, 7, [(-0.4732, 2.0**-3, 2.0**-3.5, 0.7), (-0.2157, 2.0**-9, 2.0**-1.25, 2.1),
                             (-0.0106, 2.0**23, 2.0**-38.5, -1.3)]),
    ("graded_two", 18, 4, [(-0.4291, 2.0**-11, 2.0**-39.5, 0.4), (-0.3052, 2.0**-36, 2.0**-4.5, -2.5)]),
]
for cid, n, m, parts in graded:
    add(cid, exps(n, 1.0, [(f, a * cmath.exp(1j * ph), rho) for f, a, rho, ph in parts]), 1.0,
        len(parts), m, [f for f, _, _, _ in parts],
        "exponentials with dampings from 2^-39.5 to 2^-1.25 and amplitudes from 2^-36 to 2^23: "
        "the frequencies they were built from")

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

# Total least squares (ADR 0675): for noise-free records [E1 E2] has rank p, so TLS and LS give
# the same Phi up to similarity and the same frequencies.
cases += [{**c, "id": c["id"] + "_tls", "args": {**c["args"], "total_least_squares": True},
           "source": c["source"] + "; total least squares, the same frequencies"}
          for c in list(cases) if "expected" in c]

doc = {
    "schema": 1,
    "suite": "esprit",
    "description": "ESPRIT frequencies (conventions: ESPRIT frequencies; ADR 0670).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "esprit.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/esprit.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
