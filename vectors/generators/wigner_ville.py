"""Writes vectors/cases/wigner_ville.json, stdlib only.

The discrete Wigner-Ville distribution (conventions: Wigner-Ville distribution; ADR 0919): for N
samples and M frequency bins, with L_n = min(n, N - 1 - n, (M - 1) // 2),

    W[n, k] = sum_{|m| <= L_n} x[n+m] conj(x[n-m]) exp(-j 2 pi k m / M),

real because the kernel is Hermitian in m; bin k is at k/(2M) cycles per sample.

Expected values come from closed forms where there are any: an impulse at n0 gives 1 in every bin
of row n0 and 0 elsewhere; exp(j 2 pi f n) with 2f = k0/M gives the Dirichlet kernel
sin(pi (k0 - k)(2L + 1)/M) / sin(pi (k0 - k)/M), 2L + 1 at k = k0. The rest are the direct sum,
added with math.fsum as 2 Re(...) over m > 0 plus the m = 0 term.

Run from the repo root: python vectors/generators/wigner_ville.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import cmath
import json
import math
import pathlib
import sys

cases = []


def direct(x, m):
    n_total = len(x)
    rows = []
    for n in range(n_total):
        lim = min(n, n_total - 1 - n, (m - 1) // 2)
        row = []
        for k in range(m):
            terms = [abs(x[n]) ** 2]
            for t in range(1, lim + 1):
                r = x[n + t] * complex(x[n - t]).conjugate()
                terms.append(2 * (r * cmath.exp(-2j * math.pi * k * t / m)).real)
            row.append(math.fsum(terms))
        rows.append(row)
    return rows


def add(cid, x, why, nfft=None, rows=None, tol=1e-12):
    m = nfft or len(x)
    got = direct(x, m)
    if rows is not None:
        for g, h in zip(got, rows, strict=True):
            assert all(abs(a - b) < 1e-12 for a, b in zip(g, h, strict=True)), (
                cid,
                g,
                h,
            )
    args = {"samples": x}
    if any(isinstance(v, complex) for v in x):
        args["samples"] = {
            "re": [complex(v).real for v in x],
            "im": [complex(v).imag for v in x],
        }
    if nfft is not None:
        args["nfft"] = nfft
    cases.append(
        {
            "id": f"wigner_ville.{cid}",
            "op": "wigner_ville",
            "args": args,
            "expected": got,
            "tol": {"abs": tol, "rel": tol},
            "source": why,
        }
    )


def dirichlet(k0, k, lim, m):
    if (k0 - k) % m == 0:
        return 2 * lim + 1
    return math.sin(math.pi * (k0 - k) * (2 * lim + 1) / m) / math.sin(
        math.pi * (k0 - k) / m
    )


add(
    "impulse",
    [0.0, 0.0, 3.0, 0.0, 0.0],
    "closed form: an impulse of 3 at n0 = 2 gives 9 in every bin of row 2, 0 elsewhere",
    rows=[[9.0 if n == 2 else 0.0] * 5 for n in range(5)],
)
add(
    "impulse_complex",
    [0, 0, 0, 1 - 2j, 0, 0],
    "closed form: an impulse of 1 - 2j at n0 = 3 gives |1 - 2j|^2 = 5 in every bin of row 3",
    nfft=4,
    rows=[[5.0 if n == 3 else 0.0] * 4 for n in range(6)],
)
# near the top of the doubles, by hand: direct() would overflow its own terms 2 r (ADR 1010)
for cid, x, rows, why in (
    (
        "near_the_top",
        [1e154, 2e153, 3e153],
        [[1e308] * 3, [6.4e307, -2.6e307, -2.6e307], [9e306] * 3],
        "by hand: row 0 is x0^2, row 1 x1^2 + 2 x0 x2 cos(2 pi k/3), row 2 x2^2 (ADR 1010)",
    ),
    (
        "past_the_top_at_one_bin",
        [1e154, 1e154 / math.sqrt(2), 1e154],
        [[1e308] * 3, ["inf", -5e307, -5e307], [1e308] * 3],
        "by hand: row 1 is |x1|^2 + 2 x0 x2 cos(2 pi k/3) = 5e307 + 2e308 cos(2 pi k/3), past "
        "the doubles at k = 0 only (ADR 1010)",
    ),
):
    cases.append(
        {
            "id": f"wigner_ville.{cid}",
            "op": "wigner_ville",
            "args": {"samples": x},
            "expected": rows,
            "tol": {"abs": 0, "rel": 1e-12},
            "source": why,
        }
    )
for cid, n_total, m, k0 in (
    ("tone", 16, 16, 3),
    ("tone_nfft", 12, 20, 7),
    ("tone_odd", 9, 9, 4),
):
    f = k0 / (2 * m)
    x = [cmath.exp(2j * math.pi * f * n) for n in range(n_total)]
    want = [
        [dirichlet(k0, k, min(n, n_total - 1 - n, (m - 1) // 2), m) for k in range(m)]
        for n in range(n_total)
    ]
    add(
        cid,
        x,
        f"closed form: exp(j 2 pi f n) with 2f = {k0}/{m} gives the Dirichlet kernel "
        f"sin(pi ({k0} - k)(2L + 1)/{m}) / sin(pi ({k0} - k)/{m}), 2L + 1 at k = {k0}",
        nfft=None if m == n_total else m,
        rows=want,
    )
add(
    "two_samples",
    [1.0, 2.0],
    "by hand: L = 0 in both rows, so W = |x[n]|^2: rows [1, 1] and [4, 4]",
    rows=[[1.0, 1.0], [4.0, 4.0]],
)
add(
    "three_samples",
    [1.0, 2.0, -1.0],
    "by hand: rows 0 and 2 are |x|^2; row 1 has L = 1, W = 4 + 2 (1)(-1) cos(2 pi k/3), "
    "so 2 at k = 0 and 5 at k = 1, 2",
    rows=[[1.0] * 3, [2.0, 5.0, 5.0], [1.0] * 3],
)
add("one_sample", [-2.5], "by hand: one sample, W = |x|^2 = 6.25", rows=[[6.25]])
add(
    "single_bin",
    [1.0, -3.0, 2.0],
    "by hand: M = 1, so L = 0 and W = |x[n]|^2",
    nfft=1,
    rows=[[1.0], [9.0], [4.0]],
)
real = [math.sin(0.8 * i * i) + 0.25 * i for i in range(11)]
add("real", real, "direct sum; real samples")
add("real_nfft", real[:8], "direct sum, 13 bins", nfft=13)
z = [complex(math.cos(1.1 * i * i), math.sin(0.6 * i) - 0.3) for i in range(10)]
add("complex", z, "direct sum; complex samples")
add("complex_small_nfft", z, "direct sum; 4 bins limit the lag to 1", nfft=4)
add(
    "huge",
    [math.ldexp(v, 500) for v in real[:6]],
    "direct sum of samples times 2^500: products near 2^1000, unscaled",
)
add(
    "tiny",
    [math.ldexp(v, -500) for v in real[:6]],
    "direct sum of samples times 2^-500: products near 2^-1000, still normal",
)

for cid, args, why in (
    ("empty", {"samples": []}, "no samples"),
    ("samples_nan", {"samples": [1.0, "nan"]}, "a NaN sample"),
    ("samples_inf", {"samples": [1.0, "-inf"]}, "an infinite sample"),
    ("nfft_zero", {"samples": [1.0, 2.0], "nfft": 0}, "nfft 0"),
    ("nfft_negative", {"samples": [1.0, 2.0], "nfft": -3}, "a negative nfft"),
    (
        "nan_before_nfft",
        {"samples": [1.0, "nan"], "nfft": 0},
        "both bad: samples checked first",
    ),
):
    cases.append(
        {
            "id": f"wigner_ville.{cid}",
            "op": "wigner_ville",
            "args": args,
            "error": "invalid_argument",
            "source": why,
        }
    )

doc = {
    "schema": 1,
    "suite": "wigner_ville",
    "description": "Wigner-Ville distribution (conventions: Wigner-Ville distribution; ADR 0919).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "wigner_ville.json"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(json.dumps(doc)):
        sys.exit(f"{out} is out of date: run python vectors/generators/wigner_ville.py")
    print(f"{out} is up to date")
    sys.exit(0)
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
out.write_text(
    head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n", encoding="utf-8", newline="\n"
)
print(f"wrote {out} ({len(cases)} cases)")
