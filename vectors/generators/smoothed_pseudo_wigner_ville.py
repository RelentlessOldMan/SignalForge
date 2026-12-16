"""Writes vectors/cases/smoothed_pseudo_wigner_ville.json, stdlib only.

The smoothed pseudo Wigner-Ville distribution (conventions: Smoothed pseudo Wigner-Ville
distribution; ADR 0921): for N samples, M bins, a lag window h of odd length 2P + 1 and a time
window g of odd length 2Q + 1, with r[n', m] = x[n'+m] conj(x[n'-m]) for
|m| <= min(n', N - 1 - n', P, (M - 1) // 2) and 0 otherwise,

    W[n, k] = Re sum_m h[P + m] sum_{|p| <= Q, 0 <= n+p < N} g[Q + p] r[n+p, m] exp(-j 2 pi k m / M),

bin k at k/(2M) cycles per sample. Both windows are used as given, not normalized.

Expected values come from closed forms where there are any: an impulse of a at n0 gives
h[P] g[Q + n0 - n] |a|^2 in every bin of row n, |n - n0| <= Q, and 0 elsewhere. Small cases are
worked by hand. The rest are the direct double sum of the real parts of the terms, added with
math.fsum.

Run from the repo root: python vectors/generators/smoothed_pseudo_wigner_ville.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import cmath
import json
import math
import pathlib
import sys

cases = []


def direct(x, h, g, m):
    n_total, p_h, q = len(x), (len(h) - 1) // 2, (len(g) - 1) // 2
    rows = []
    for n in range(n_total):
        row = []
        for k in range(m):
            terms = []
            for p in range(-q, q + 1):
                c = n + p
                if not 0 <= c < n_total:
                    continue
                lim = min(c, n_total - 1 - c, p_h, (m - 1) // 2)
                for t in range(-lim, lim + 1):
                    terms.append(
                        (
                            g[q + p]
                            * h[p_h + t]
                            * x[c + t]
                            * complex(x[c - t]).conjugate()
                            * cmath.exp(-2j * math.pi * k * t / m)
                        ).real
                    )
            row.append(math.fsum(terms))
        rows.append(row)
    return rows


def add(cid, x, h, g, why, nfft=None, rows=None):
    got = direct(x, h, g, nfft or len(x))
    if rows is not None:
        for a_row, w_row in zip(got, rows, strict=True):
            assert all(abs(a - b) < 1e-12 for a, b in zip(a_row, w_row, strict=True)), (
                cid,
                a_row,
                w_row,
            )
    args = {"samples": x, "lag_window": h, "time_window": g}
    if any(isinstance(v, complex) for v in x):
        args["samples"] = {
            "re": [complex(v).real for v in x],
            "im": [complex(v).imag for v in x],
        }
    if nfft is not None:
        args["nfft"] = nfft
    cases.append(
        {
            "id": f"smoothed_pseudo_wigner_ville.{cid}",
            "op": "smoothed_pseudo_wigner_ville",
            "args": args,
            "expected": got,
            "tol": {"abs": 1e-12, "rel": 1e-12},
            "source": why,
        }
    )


def hann_symmetric(n):
    return [0.5 - 0.5 * math.cos(2 * math.pi * (i + 1) / (n + 1)) for i in range(n)]


g5 = [0.2, 0.6, 1.0, 0.4, 0.1]
add(
    "impulse",
    [0.0, 0.0, 0.0, -2.0, 0.0, 0.0, 0.0],
    [0.25, 0.5, 0.75],
    g5,
    "closed form: an impulse of -2 at n0 = 3 gives h[P] g[Q + 3 - n] |a|^2 = 2 g[5 - n] in every "
    "bin of rows 1 to 5, 0 elsewhere",
    rows=[[2.0 * g5[5 - n] if 1 <= n <= 5 else 0.0] * 7 for n in range(7)],
)
add(
    "no_lag",
    [1.0, 2.0, -1.0],
    [1.0],
    [0.5, 1.0, 0.5],
    "by hand: P = 0, so r = |x|^2 = 1, 4, 1 smoothed by g: 3, 5, 3 in every bin",
    rows=[[3.0] * 3, [5.0] * 3, [3.0] * 3],
)
add(
    "three_samples",
    [1.0, 2.0, -1.0],
    [0.5, 1.0, 0.5],
    [1.0, 1.0, 1.0],
    "by hand: lag 0 sums to 5, 6, 5; lags +-1 only at row 1, -1 each, reaching every row; "
    "W = R0 - cos(2 pi k/3): 4, 5.5, 5.5 then 5, 6.5, 6.5 then 4, 5.5, 5.5",
    rows=[[4.0, 5.5, 5.5], [5.0, 6.5, 6.5], [4.0, 5.5, 5.5]],
)
real = [math.sin(0.8 * i * i) + 0.25 * i for i in range(14)]
add(
    "hann",
    real,
    hann_symmetric(7),
    hann_symmetric(5),
    "direct sum; symmetric Hann windows",
)
add(
    "long_windows",
    real[:9],
    hann_symmetric(21),
    hann_symmetric(23),
    "direct sum; both windows longer than the signal",
)
z = [complex(math.cos(1.1 * i * i), math.sin(0.6 * i) - 0.3) for i in range(12)]
add(
    "complex",
    z,
    hann_symmetric(5),
    [0.5, 1.0, 0.5],
    "direct sum; complex samples",
    nfft=16,
)
add(
    "asymmetric",
    z,
    [0.1, 0.4, 1.0, 0.7, -0.2],
    [0.3, -0.1, 1.0, 0.8, 0.2, 0.05, 0.6],
    "direct sum of the real parts; asymmetric windows",
)
add(
    "small_nfft",
    z,
    [1.0, 0.5, 0.25, 0.5, 1.0],
    [1.0, 2.0, 1.0],
    "direct sum; 3 bins limit the lag to 1",
    nfft=3,
)

ok = {"samples": [1.0, 2.0], "lag_window": [1.0], "time_window": [1.0]}
for cid, change, why in (
    ("samples_empty", {"samples": []}, "no samples"),
    ("samples_nan", {"samples": [1.0, "nan"]}, "a NaN sample"),
    ("lag_window_empty", {"lag_window": []}, "an empty lag window"),
    ("lag_window_even", {"lag_window": [1.0, 1.0]}, "an even lag window"),
    ("lag_window_nan", {"lag_window": [1.0, "nan", 1.0]}, "a NaN lag weight"),
    ("time_window_empty", {"time_window": []}, "an empty time window"),
    ("time_window_even", {"time_window": [1.0, 1.0]}, "an even time window"),
    ("time_window_inf", {"time_window": ["-inf"]}, "an infinite time weight"),
    ("nfft_zero", {"nfft": 0}, "nfft 0"),
    (
        "samples_before_lag_window",
        {"samples": [1.0, "nan"], "lag_window": [1.0, 1.0]},
        "both bad: samples checked first",
    ),
    (
        "lag_before_time_window",
        {"lag_window": [1.0, 1.0], "time_window": [1.0, 1.0]},
        "both bad: lag window checked before time window",
    ),
    (
        "time_window_before_nfft",
        {"time_window": [1.0, 1.0], "nfft": 0},
        "both bad: time window checked before nfft",
    ),
):
    cases.append(
        {
            "id": f"smoothed_pseudo_wigner_ville.{cid}",
            "op": "smoothed_pseudo_wigner_ville",
            "args": {**ok, **change},
            "error": "invalid_argument",
            "source": why,
        }
    )

doc = {
    "schema": 1,
    "suite": "smoothed_pseudo_wigner_ville",
    "description": (
        "Smoothed pseudo Wigner-Ville distribution (conventions: Smoothed pseudo Wigner-Ville "
        "distribution; ADR 0921)."
    ),
    "cases": cases,
}
out = (
    pathlib.Path(__file__).resolve().parents[1]
    / "cases"
    / "smoothed_pseudo_wigner_ville.json"
)
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(json.dumps(doc)):
        sys.exit(
            f"{out} is out of date: run python vectors/generators/smoothed_pseudo_wigner_ville.py"
        )
    print(f"{out} is up to date")
    sys.exit(0)
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
out.write_text(
    head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n", encoding="utf-8", newline="\n"
)
print(f"wrote {out} ({len(cases)} cases)")
