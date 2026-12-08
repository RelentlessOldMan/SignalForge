"""Writes vectors/cases/dwt.json, stdlib only.

Discrete wavelet transform, one level, periodic (conventions: Discrete wavelet transform;
ADR 0736). The taps are formed from sqrt(2) and sqrt(3) in decimal at 40 digits, the sums
a_k = sum h_j x[(2k + j) mod N] and d_k = sum g_j x[(2k + j) mod N], g_j = (-1)^j h_{L-1-j},
taken at that precision, and the inverse likewise from x[(2k + j) mod N] += h_j a_k + g_j d_k,
then rounded once to doubles.

Run from the repo root: python vectors/generators/dwt.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import json
import pathlib
import sys
from decimal import Decimal, getcontext

getcontext().prec = 40
S2, S3 = Decimal(2).sqrt(), Decimal(3).sqrt()
TAPS = {
    "haar": [1 / S2, 1 / S2],
    "db2": [(1 + S3) / (4 * S2), (3 + S3) / (4 * S2), (3 - S3) / (4 * S2), (1 - S3) / (4 * S2)],
}
TOL = {"abs": 1e-15, "rel": 1e-15}
cases = []


def filters(wavelet):
    h = TAPS[wavelet]
    return h, [h[-1 - j] if j % 2 == 0 else -h[-1 - j] for j in range(len(h))]


def forward(x, wavelet):
    h, g = filters(wavelet)
    n, xs = len(x), [Decimal(v) for v in x]
    a = [sum(h[j] * xs[(2 * k + j) % n] for j in range(len(h))) for k in range(n // 2)]
    d = [sum(g[j] * xs[(2 * k + j) % n] for j in range(len(h))) for k in range(n // 2)]
    return [float(v) for v in a], [float(v) for v in d]


def inverse(a, d, wavelet):
    h, g = filters(wavelet)
    n = 2 * len(a)
    y = [Decimal(0)] * n
    for k in range(len(a)):
        for j in range(len(h)):
            y[(2 * k + j) % n] += h[j] * Decimal(a[k]) + g[j] * Decimal(d[k])
    return [float(v) for v in y]


def add(cid, x, wavelet, why, tol=TOL):
    a, d = forward(x, wavelet)
    cases.append({"id": f"dwt.{cid}", "op": "dwt", "args": {"samples": x, "wavelet": wavelet},
                  "expected": {"approximation": a, "detail": d}, "tol": tol, "source": why})


def add_inverse(cid, a, d, wavelet, why, tol=TOL):
    cases.append({"id": f"dwt.{cid}", "op": "idwt",
                  "args": {"approximation": a, "detail": d, "wavelet": wavelet},
                  "expected": inverse(a, d, wavelet), "tol": tol, "source": why})


X = [0.3, -0.7, 1.1, 0.4, -0.9, 0.2, 0.8, -0.6, 0.5, 1.3, -0.1, 0.05]
BIG = 1.7976931348623157e308
add("haar_hand", [1.0, 2.0, 3.0, 5.0], "haar", "Haar: (x0 + x1)/sqrt2, (x0 - x1)/sqrt2, small enough to check by hand; "
    "decimal at 40 digits")
add("haar", X, "haar", "Haar, 12 samples, decimal at 40 digits")
add("db2", X, "db2", "Daubechies 2, 12 samples, decimal at 40 digits; the last pair wraps")
add("db2_impulse", [1.0] + [0.0] * 7, "db2",
    "Daubechies 2 of an impulse: the taps, h0 and h2 at k = 0 and 3 (the wrap)")
add("db2_two", [0.6, -1.7], "db2", "Daubechies 2 on two samples, the filter wrapping twice")
add("db2_line", [0.25 * i - 1.0 for i in range(16)], "db2",
    "Daubechies 2 of a line: detail 0 but where the filter wraps (two vanishing moments)")
XBIG = [BIG, 0.75 * BIG, -BIG, -0.5 * BIG]
add("db2_partial_overflow", XBIG, "db2",
    "Daubechies 2 at the largest double: partial sums reach 1.13 BIG, every result fits",
    {"abs": 0.0, "rel": 1e-15})
add("db2_tiny", [5e-324, -1.5e-323, 2.5e-323, 1e-323], "db2",
    "Daubechies 2 of subnormals: scaled up, each sum is rounded once to a subnormal, so exactly "
    "the rounded decimal sum", {"abs": 0.0, "rel": 0.0})
add("haar_wide_range", [1e308, 1e308, 1e-300, 1e-300], "haar",
    "Haar of samples 1e308 and 1e-300: a_1 = 1.41e-300 is far above the subnormals and must not "
    "be lost to the large samples' scale (review of ADR 0736); decimal at 40 digits",
    {"abs": 0.0, "rel": 1e-15})
add("db2_wide_range", [1e300, 0.0, 1e-20, 3e-20, -2e-20, 5e-21], "db2",
    "Daubechies 2 with one sample 1e300 and the rest near 1e-20: each sum keeps its own digits; "
    "decimal at 40 digits", {"abs": 0.0, "rel": 1e-15})
add_inverse("haar_inverse", [3.0, -1.0], [1.0, 2.0], "haar",
            "Haar inverse by hand: x_2k = (a_k + d_k)/sqrt2, x_2k+1 = (a_k - d_k)/sqrt2")
add_inverse("db2_inverse", X[:6], X[6:], "db2", "Daubechies 2 inverse, decimal at 40 digits")
add_inverse("db2_inverse_one", [0.6], [-1.7], "db2",
            "Daubechies 2 inverse of one pair, the filter wrapping twice")
add_inverse("db2_inverse_big", *forward(XBIG, "db2"), "db2",
            "Daubechies 2 inverse of db2_partial_overflow's coefficients, back to its samples "
            "near the largest double; every partial sum fits", {"abs": 0.0, "rel": 1e-15})
add_inverse("haar_inverse_wide_range", [1e308, 1e-300], [0.0, 2e-300], "haar",
            "Haar inverse with coefficients 1e308 and 1e-300: the small samples come back "
            "(review of ADR 0736); decimal at 40 digits", {"abs": 0.0, "rel": 1e-15})
add_inverse("db2_inverse_overflow", [BIG, -0.5 * BIG], [BIG, -0.5 * BIG], "db2",
            "Daubechies 2 inverse at the largest double: h0 a0 + g0 d0 is 1.27 BIG, past the "
            "doubles, and the result fits (0.92 BIG); decimal at 40 digits",
            {"abs": 0.0, "rel": 1e-15})


def err(cid, why, op="dwt", **args):
    base = ({"samples": [1.0, 2.0], "wavelet": "haar"} if op == "dwt"
            else {"approximation": [1.0], "detail": [2.0], "wavelet": "haar"})
    base.update(args)
    cases.append({"id": f"dwt.{cid}", "op": op, "args": base, "error": "invalid_argument",
                  "source": why})


err("odd", "samples must have an even length", samples=[1.0, 2.0, 3.0])
err("empty", "samples must not be empty", samples=[])
err("unknown_wavelet", "only haar and db2", wavelet="db4")
err("inverse_lengths", "approximation and detail must be as long", op="idwt", detail=[1.0, 2.0])
err("inverse_longer_approximation", "approximation and detail must be as long", op="idwt",
    approximation=[1.0, 2.0])
err("inverse_empty", "coefficients must not be empty", op="idwt", approximation=[], detail=[])

doc = {
    "schema": 1,
    "suite": "dwt",
    "description": "Discrete wavelet transform, one level, periodic (conventions: Discrete wavelet "
                   "transform; ADR 0736).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "dwt.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/dwt.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
