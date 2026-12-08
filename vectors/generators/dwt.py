"""Writes vectors/cases/dwt.json, stdlib only.

Discrete wavelet transform, periodic, one level and multilevel (conventions: Discrete wavelet
transform; ADRs 0736 and 0741). The taps are formed from sqrt(2) and sqrt(3) in decimal at 40
digits, the sums a_k = sum h_j x[(2k + j) mod N] and d_k = sum g_j x[(2k + j) mod N],
g_j = (-1)^j h_{L-1-j}, taken at that precision, and the inverse likewise from
x[(2k + j) mod N] += h_j a_k + g_j d_k, then rounded once to doubles. Multilevel cases carry
the exact sums from level to level and round once at the end, subnormal ones too (ADR 0743).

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


def forward_exact(xs, wavelet):
    h, g = filters(wavelet)
    n = len(xs)
    a = [sum(h[j] * xs[(2 * k + j) % n] for j in range(len(h))) for k in range(n // 2)]
    d = [sum(g[j] * xs[(2 * k + j) % n] for j in range(len(h))) for k in range(n // 2)]
    return a, d


def inverse_exact(a, d, wavelet):
    h, g = filters(wavelet)
    n = 2 * len(a)
    y = [Decimal(0)] * n
    for k in range(len(a)):
        for j in range(len(h)):
            y[(2 * k + j) % n] += h[j] * a[k] + g[j] * d[k]
    return y


def forward(x, wavelet):
    a, d = forward_exact([Decimal(v) for v in x], wavelet)
    return [float(v) for v in a], [float(v) for v in d]


def inverse(a, d, wavelet):
    y = inverse_exact([Decimal(v) for v in a], [Decimal(v) for v in d], wavelet)
    return [float(v) for v in y]


def enc(v):
    # a double past the largest is written as the vectors' "inf"
    return v if abs(v) != float("inf") else ("inf" if v > 0 else "-inf")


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

X16 = X + [0.7, -0.4, 0.9, -1.2]


TINY = Decimal(2) ** -1074


def no_ties(values):
    # a subnormal result rounds once onto multiples of 2^-1074: none may be near a tie, so the
    # code's rounding of its scaled levels cannot flip it (ADR 0743)
    for v in values:
        if abs(v) < 2 * Decimal(2) ** -1022:
            f = abs(v) / TINY % 1
            assert abs(f - Decimal("0.5")) > Decimal("1e-6"), v


def add_multi(cid, x, wavelet, levels, why, tol=TOL):
    # each level transforms the last level's exact approximation; rounded once at the end
    a, ds = [Decimal(v) for v in x], []
    for _ in range(levels):
        a, d = forward_exact(a, wavelet)
        ds.insert(0, d)
    no_ties([v for c in [a] + ds for v in c])
    out = [[enc(float(v)) for v in c] for c in [a] + ds]
    cases.append({"id": f"dwt.{cid}", "op": "dwt_multilevel",
                  "args": {"samples": x, "wavelet": wavelet, "levels": levels},
                  "expected": out, "tol": tol, "source": why})


def add_multi_inverse(cid, coefficients, wavelet, why, tol=TOL):
    a = [Decimal(v) for v in coefficients[0]]
    for d in coefficients[1:]:
        a = inverse_exact(a, [Decimal(v) for v in d], wavelet)
    no_ties(a)
    cases.append({"id": f"dwt.{cid}", "op": "idwt_multilevel",
                  "args": {"coefficients": coefficients, "wavelet": wavelet},
                  "expected": [enc(float(v)) for v in a], "tol": tol, "source": why})


add_multi("multilevel_haar", X16, "haar", 2,
          "Haar, two levels of 16 samples (ADR 0741): exact sums carried level to level, "
          "decimal at 40 digits")
add_multi("multilevel_db2", X16, "db2", 3,
          "Daubechies 2, three levels of 16 samples, the last on 4 approximations wrapping; "
          "decimal at 40 digits")
add_multi("multilevel_db2_full", X[:8], "db2", 3,
          "Daubechies 2, three levels of 8 samples down to one approximation, the last level "
          "wrapping twice; decimal at 40 digits")
add_multi("multilevel_one_level", X, "db2", 1,
          "One level is dwt: [a_1, d_1] of dwt.db2's samples; decimal at 40 digits")
add_multi("multilevel_haar_constant", [2.0] * 8, "haar", 3,
          "Haar of a constant 2, three levels: a_3 = 2 * 8 / sqrt8 = 4 sqrt2, every detail 0")
add_multi("multilevel_last_level_overflow", [0.6 * BIG] * 4, "haar", 2,
          "Haar of 0.6 BIG, two levels: a_1 = 0.85 BIG fits, a_2 = 1.2 BIG is past the doubles, "
          "as one dwt gives it", {"abs": 0.0, "rel": 1e-15})
add_multi_inverse("multilevel_inverse_db2", [X16[:2], X16[2:4], X16[4:8], X16[8:]], "db2",
                  "Daubechies 2 inverse of three levels: exact sums carried level to level, "
                  "decimal at 40 digits")
add_multi_inverse("multilevel_inverse_haar", [[3.0], [-1.0], [1.0, 2.0]], "haar",
                  "Haar inverse of two levels: a_1 = (sqrt2, 2 sqrt2), then x by hand from "
                  "a_1 and d_1; decimal at 40 digits")
add_multi_inverse("multilevel_inverse_one_pair", [X[:6], X[6:]], "db2",
                  "One pair is idwt: dwt.db2_inverse's samples; decimal at 40 digits")
add_multi_inverse("multilevel_inverse_last_level_overflow", [[BIG], [BIG]], "haar",
                  "Haar inverse of (BIG, BIG): x_0 = sqrt2 BIG is past the doubles, as one idwt "
                  "gives it, and x_1 = 0", {"abs": 0.0, "rel": 1e-15})

SUB = [k * 5e-324 for k in (7, 3, -5, 11, 2, -8, 4, 6)]  # haar level 2 sums even, no ties
add_multi("multilevel_subnormal_haar", SUB, "haar", 3,
          "Haar, three levels of subnormal samples (multiples of 2^-1074): each coefficient the "
          "exact transform rounded once to the subnormals, not level by level (ADR 0743); "
          "decimal at 40 digits", {"abs": 0.0, "rel": 1e-15})
add_multi("multilevel_subnormal_db2", SUB, "db2", 2,
          "Daubechies 2, two levels of subnormal samples, rounded once (ADR 0743); decimal at 40 "
          "digits", {"abs": 0.0, "rel": 1e-15})
add_multi_inverse("multilevel_inverse_subnormal", [SUB[:1], SUB[1:2], SUB[2:4], SUB[4:]],
                  "db2", "Daubechies 2 inverse of three levels of subnormal coefficients, each "
                  "sample rounded once (ADR 0743); decimal at 40 digits",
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


def err_multi(cid, why, op="dwt_multilevel", **args):
    base = ({"samples": [1.0, 2.0, 3.0, 4.0], "wavelet": "haar", "levels": 2}
            if op == "dwt_multilevel"
            else {"coefficients": [[1.0], [2.0], [3.0, 4.0]], "wavelet": "haar"})
    base.update(args)
    cases.append({"id": f"dwt.{cid}", "op": op, "args": base, "error": "invalid_argument",
                  "source": why})


err_multi("multilevel_zero_levels", "levels must be at least 1", levels=0)
err_multi("multilevel_negative_levels", "levels must be at least 1", levels=-1)
err_multi("multilevel_too_many_levels", "4 samples hold two levels, not three", levels=3)
err_multi("multilevel_length", "12 samples are not divisible by 2^3", samples=X, levels=3)
err_multi("multilevel_empty", "samples must not be empty", samples=[])
err_multi("multilevel_unknown_wavelet", "only haar and db2", wavelet="db4")
err_multi("multilevel_not_finite", "samples must be finite", samples=[1.0, "nan", 3.0, 4.0])
err_multi("multilevel_intermediate_overflow",
          "Haar of 0.9 BIG: a_1 = 1.27 BIG is past the doubles before the last level (ADR 0741)",
          samples=[0.9 * BIG] * 4)
err_multi("multilevel_inverse_one_array", "coefficients need at least two arrays",
          op="idwt_multilevel", coefficients=[[1.0]])
err_multi("multilevel_inverse_none", "coefficients need at least two arrays",
          op="idwt_multilevel", coefficients=[])
err_multi("multilevel_inverse_first_lengths", "the first two arrays must be as long",
          op="idwt_multilevel", coefficients=[[1.0], [2.0, 3.0], [4.0, 5.0, 6.0, 7.0]])
err_multi("multilevel_inverse_doubling", "each later array must be twice the one before",
          op="idwt_multilevel", coefficients=[[1.0], [2.0], [3.0, 4.0, 5.0]])
err_multi("multilevel_inverse_doubling_last", "each later array must be twice the one before",
          op="idwt_multilevel", coefficients=[[1.0], [2.0], [3.0, 4.0], [5.0, 6.0]])
err_multi("multilevel_inverse_empty", "the first arrays must not be empty",
          op="idwt_multilevel", coefficients=[[], []])
err_multi("multilevel_inverse_not_finite", "coefficients must be finite",
          op="idwt_multilevel", coefficients=[[1.0], [2.0], [3.0, "inf"]])
err_multi("multilevel_inverse_intermediate_overflow",
          "Haar inverse of (BIG, BIG) gives sqrt2 BIG, past the doubles, before the last level "
          "(ADR 0741)", op="idwt_multilevel", coefficients=[[BIG], [BIG], [0.0, 0.0]])

doc = {
    "schema": 1,
    "suite": "dwt",
    "description": "Discrete wavelet transform, periodic, one level and multilevel (conventions: "
                   "Discrete wavelet transform; ADRs 0736, 0741 and 0743).",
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
