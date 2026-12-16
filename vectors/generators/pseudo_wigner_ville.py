"""Writes vectors/cases/pseudo_wigner_ville.json, stdlib only.

The pseudo Wigner-Ville distribution (conventions: Pseudo Wigner-Ville distribution; ADR 0920):
for N samples, M bins and a lag window h of odd length 2P + 1, with
L_n = min(n, N - 1 - n, P, (M - 1) // 2),

    W[n, k] = Re sum_{|m| <= L_n} h[P + m] x[n+m] conj(x[n-m]) exp(-j 2 pi k m / M),

bin k at k/(2M) cycles per sample. The window is used as given, not normalized.

Expected values come from closed forms where there are any: an impulse of a at n0 gives
h[P] |a|^2 in every bin of row n0 and 0 elsewhere; exp(j 2 pi f n) with 2f = k0/M under a window of
ones gives the Dirichlet kernel of half-width L_n. The rest are the direct sum of the real parts of
the terms, added with math.fsum.

Run from the repo root: python vectors/generators/pseudo_wigner_ville.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import cmath
import json
import math
import pathlib
import sys

cases = []


def direct(x, h, m):
    n_total, p = len(x), (len(h) - 1) // 2
    rows = []
    for n in range(n_total):
        lim = min(n, n_total - 1 - n, p, (m - 1) // 2)
        row = []
        for k in range(m):
            terms = [
                (
                    h[p + t]
                    * x[n + t]
                    * complex(x[n - t]).conjugate()
                    * cmath.exp(-2j * math.pi * k * t / m)
                ).real
                for t in range(-lim, lim + 1)
            ]
            row.append(math.fsum(terms))
        rows.append(row)
    return rows


def add(cid, x, h, why, nfft=None, rows=None):
    got = direct(x, h, nfft or len(x))
    if rows is not None:
        for g, w in zip(got, rows, strict=True):
            assert all(abs(a - b) < 1e-12 for a, b in zip(g, w, strict=True)), (
                cid,
                g,
                w,
            )
    args = {"samples": x, "lag_window": h}
    if any(isinstance(v, complex) for v in x):
        args["samples"] = {
            "re": [complex(v).real for v in x],
            "im": [complex(v).imag for v in x],
        }
    if nfft is not None:
        args["nfft"] = nfft
    cases.append(
        {
            "id": f"pseudo_wigner_ville.{cid}",
            "op": "pseudo_wigner_ville",
            "args": args,
            "expected": got,
            "tol": {"abs": 1e-12, "rel": 1e-12},
            "source": why,
        }
    )


def dirichlet(k0, k, lim, m):
    if (k0 - k) % m == 0:
        return 2 * lim + 1
    return math.sin(math.pi * (k0 - k) * (2 * lim + 1) / m) / math.sin(
        math.pi * (k0 - k) / m
    )


def hann_symmetric(n):
    return [0.5 - 0.5 * math.cos(2 * math.pi * (i + 1) / (n + 1)) for i in range(n)]


add(
    "impulse",
    [0.0, 0.0, -2.0, 0.0, 0.0, 0.0],
    [0.25, 0.5, 0.75],
    "closed form: an impulse of -2 at n0 = 2 gives h[P] |a|^2 = 0.5 * 4 = 2 in every bin of row 2",
    rows=[[2.0 if n == 2 else 0.0] * 6 for n in range(6)],
)
for cid, n_total, m, k0, p in (("tone", 16, 16, 5, 3), ("tone_nfft", 10, 14, 3, 2)):
    f = k0 / (2 * m)
    x = [cmath.exp(2j * math.pi * f * n) for n in range(n_total)]
    want = [
        [
            dirichlet(k0, k, min(n, n_total - 1 - n, p, (m - 1) // 2), m)
            for k in range(m)
        ]
        for n in range(n_total)
    ]
    add(
        cid,
        x,
        [1.0] * (2 * p + 1),
        f"closed form: exp(j 2 pi f n) with 2f = {k0}/{m} under {2 * p + 1} ones gives the "
        f"Dirichlet kernel of half-width min(n, N - 1 - n, {p}), 2L + 1 at k = {k0}",
        nfft=None if m == n_total else m,
        rows=want,
    )
add(
    "three_samples",
    [1.0, 2.0, -1.0],
    [0.5, 1.0, 0.5],
    "by hand: rows 0 and 2 are |x|^2; row 1 has L = 1, W = 4 + 2 (0.5)(1)(-1) cos(2 pi k/3), so "
    "3 at k = 0 and 4.5 at k = 1, 2",
    rows=[[1.0] * 3, [3.0, 4.5, 4.5], [1.0] * 3],
)
add(
    "window_of_one",
    [1.0, -3.0, 2.0, 0.5],
    [2.0],
    "by hand: P = 0, so W = h[0] |x[n]|^2 in every bin",
    rows=[[2.0] * 4, [18.0] * 4, [8.0] * 4, [0.5] * 4],
)
real = [math.sin(0.8 * i * i) + 0.25 * i for i in range(14)]
add("hann", real, hann_symmetric(7), "direct sum; symmetric Hann lag window of 7")
add(
    "long_window",
    real[:9],
    hann_symmetric(21),
    "direct sum; a window longer than the signal",
)
z = [complex(math.cos(1.1 * i * i), math.sin(0.6 * i) - 0.3) for i in range(12)]
add("complex", z, hann_symmetric(5), "direct sum; complex samples", nfft=16)
add(
    "asymmetric",
    z,
    [0.1, 0.4, 1.0, 0.7, -0.2],
    "direct sum of the real parts; an asymmetric window",
)
add(
    "small_nfft",
    z,
    [1.0, 0.5, 0.25, 0.5, 1.0],
    "direct sum; 3 bins limit the lag to 1",
    nfft=3,
)

for cid, args, why in (
    ("samples_empty", {"samples": [], "lag_window": [1.0]}, "no samples"),
    ("samples_nan", {"samples": [1.0, "nan"], "lag_window": [1.0]}, "a NaN sample"),
    ("window_empty", {"samples": [1.0, 2.0], "lag_window": []}, "an empty window"),
    (
        "window_even",
        {"samples": [1.0, 2.0], "lag_window": [1.0, 1.0]},
        "an even window",
    ),
    (
        "window_nan",
        {"samples": [1.0, 2.0], "lag_window": [1.0, "nan", 1.0]},
        "a NaN weight",
    ),
    (
        "window_inf",
        {"samples": [1.0, 2.0], "lag_window": ["inf"]},
        "an infinite weight",
    ),
    ("nfft_zero", {"samples": [1.0, 2.0], "lag_window": [1.0], "nfft": 0}, "nfft 0"),
    (
        "samples_before_window",
        {"samples": [1.0, "nan"], "lag_window": [1.0, 1.0]},
        "both bad: samples checked first",
    ),
    (
        "window_before_nfft",
        {"samples": [1.0, 2.0], "lag_window": [1.0, 1.0], "nfft": 0},
        "both bad: window checked before nfft",
    ),
):
    cases.append(
        {
            "id": f"pseudo_wigner_ville.{cid}",
            "op": "pseudo_wigner_ville",
            "args": args,
            "error": "invalid_argument",
            "source": why,
        }
    )

doc = {
    "schema": 1,
    "suite": "pseudo_wigner_ville",
    "description": (
        "Pseudo Wigner-Ville distribution (conventions: Pseudo Wigner-Ville distribution; ADR 0920)."
    ),
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "pseudo_wigner_ville.json"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(json.dumps(doc)):
        sys.exit(
            f"{out} is out of date: run python vectors/generators/pseudo_wigner_ville.py"
        )
    print(f"{out} is up to date")
    sys.exit(0)
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
out.write_text(
    head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n", encoding="utf-8", newline="\n"
)
print(f"wrote {out} ({len(cases)} cases)")
