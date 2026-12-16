"""Writes vectors/cases/covariance_method_psd.json, stdlib only.

Covariance-method AR PSD (conventions: covariance-method AR PSD; ADR 0680). Each case writes out
the forward prediction equations sum_j a_j x[n-j] = -x[n], n = p ... N-1 (with modified also the
backward ones sum_j a_j conj(x[n-p+j]) = -conj(x[n-p])), solves the normal equations
(Y^H Y) a = -Y^H y by complex Cholesky, takes sigma^2 as the residual energy over the number of
equations, and evaluates sigma^2 / (fs |sum_j a_j e^(-2 pi i j k/M)|^2) at each bin with cmath.
x = [1, 2, 3] at order 1 is pinned to exact fractions: a1 = -8/5, sigma^2 = 1/10, and with
modified a1 = -8/9 (the Burg k1 of the same record), sigma^2 = 17/18.

Run from the repo root: python vectors/generators/covariance_method_psd.py [--check]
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


def fit(x, p, modified):
    x = [complex(v) for v in x]
    n = len(x)
    rows = [[x[k - j] for j in range(1, p + 1)] for k in range(p, n)]
    rhs = [-x[k] for k in range(p, n)]
    if modified:
        rows += [[x[k - p + j].conjugate() for j in range(1, p + 1)] for k in range(p, n)]
        rhs += [-x[k - p].conjugate() for k in range(p, n)]
    g = [[sum(r[i].conjugate() * r[j] for r in rows) for j in range(p)] for i in range(p)]
    h = [sum(r[i].conjugate() * t for r, t in zip(rows, rhs)) for i in range(p)]
    low = [[0j] * p for _ in range(p)]
    for j in range(p):
        d = g[j][j].real - sum(abs(low[j][k]) ** 2 for k in range(j))
        assert d > 1e-9 * g[j][j].real, "the normal equations are not well conditioned"
        low[j][j] = complex(math.sqrt(d))
        for i in range(j + 1, p):
            s = sum(low[i][k] * low[j][k].conjugate() for k in range(j))
            low[i][j] = (g[i][j] - s) / low[j][j]
    y = []
    for i in range(p):
        y.append((h[i] - sum(low[i][k] * y[k] for k in range(i))) / low[i][i])
    a = [0j] * p
    for i in reversed(range(p)):
        s = sum(low[k][i].conjugate() * a[k] for k in range(i + 1, p))
        a[i] = (y[i] - s) / low[i][i].conjugate()
    energy = math.fsum(abs(sum(r[j] * a[j] for j in range(p)) - t) ** 2 for r, t in zip(rows, rhs))
    return [1 + 0j] + a, energy / len(rows)


a, s2 = fit([1.0, 2.0, 3.0], 1, False)
assert abs(a[1] + 8 / 5) < 1e-15 and abs(s2 - 1 / 10) < 1e-15
a, s2 = fit([1.0, 2.0, 3.0], 1, True)
assert abs(a[1] + 8 / 9) < 1e-15 and abs(s2 - 17 / 18) < 1e-15


def density(x, fs, p, modified, nfft, one_sided):
    is_complex = any(isinstance(v, complex) for v in x)
    side = (not is_complex) if one_sided is None else one_sided
    n = len(x)
    m = n if nfft is None else nfft
    a, s2 = fit(x, p, modified)
    two = []
    for k in range(m):
        big_a = sum(a[j] * cmath.exp(-2j * math.pi * j * k / m) for j in range(p + 1))
        two.append(s2 / (fs * abs(big_a) ** 2))
    if side:
        top = m // 2
        psd = [two[k] * (1 if k == 0 or (m % 2 == 0 and k == top) else 2) for k in range(top + 1)]
        freqs = [k * fs / m for k in range(top + 1)]
    else:
        order = [(i + m - m // 2) % m for i in range(m)]
        psd = [two[k] for k in order]
        freqs = [(k if k <= (m - 1) // 2 else k - m) * fs / m for k in order]
    return {"frequencies": freqs, "psd": psd, "sample_rate": fs, "nperseg": n, "num_segments": 1,
            "one_sided": side, "bin_width": fs / m, "enbw_hz": fs / n, "nfft": m}


def args_of(x, fs, p, modified, nfft, one_sided):
    is_complex = any(isinstance(v, complex) for v in x)
    args = {"samples": ({"re": [complex(v).real for v in x], "im": [complex(v).imag for v in x]}
                        if is_complex else x),
            "sample_rate": fs, "order": p}
    if modified:
        args["modified"] = True
    if nfft is not None:
        args["nfft"] = nfft
    if one_sided is not None:
        args["one_sided"] = one_sided
    return args


def add(cid, x, fs, p, why, modified=False, nfft=None, one_sided=None, expected=None):
    cases.append({"id": f"covariance_method_psd.{cid}", "op": "covariance_method_psd",
                  "args": args_of(x, fs, p, modified, nfft, one_sided),
                  "expected": expected or density(x, fs, p, modified, nfft, one_sided),
                  "tol": TOL, "source": why})


add("three_samples", [1.0, 2.0, 3.0], 1.0, 1,
    "x = [1, 2, 3], order 1: a1 = -8/5, sigma^2 = ((2 - 8/5)^2 + (3 - 16/5)^2)/2 = 1/10; M = 4",
    nfft=4)
add("three_samples_modified", [1.0, 2.0, 3.0], 1.0, 1,
    "x = [1, 2, 3], order 1, modified: a1 = -8/9, sigma^2 = 306/81/4 = 17/18; M = 4",
    modified=True, nfft=4)
rng = random.Random(1)
x = [round(rng.uniform(-2, 2), 3) for _ in range(12)]
add("order_two", x, 1.0, 2, "order 2 from 12 samples by the normal equations, one-sided")
add("order_three_odd_nfft", x, 1.0, 3, "order 3, M = 9 (odd), interior doubled", nfft=9)
add("order_three_modified", x, 1.0, 3, "order 3, modified, M = 16", modified=True, nfft=16)
add("order_five_modified_short", x[:8], 1.0, 5,
    "order 5 from 8 samples, modified: 6 equations, more than 5", modified=True)
x = [2 * math.cos(2 * math.pi * 0.11 * k + 0.3) + 0.3 * (rng.random() - 0.5) for k in range(40)]
add("real_tone_hz", x, 100.0, 4, "real cosine at 11 Hz and noise, fs 100, order 4, M = 64",
    nfft=64)
add("real_tone_hz_modified", x, 100.0, 4, "the same, modified", modified=True, nfft=64)
add("two_sided_real", [1.0, 2.0, 3.0, -1.0, 0.5], 3.0, 2,
    "real input, one_sided = false: shifted bins", nfft=6, one_sided=False)
xc = [complex(rng.uniform(-1, 1), rng.uniform(-1, 1)) for _ in range(9)]
add("complex_order_two", xc, 4.0, 2, "complex order 2 from 9 samples; M = 8, shifted", nfft=8)
add("complex_order_two_modified", xc, 4.0, 2,
    "complex order 2, modified, conjugated backward rows; M = 7, shifted", modified=True, nfft=7)
xs = [complex(rng.uniform(-1, 1), rng.uniform(-1, 1)) for _ in range(16)]
base = density(xs, 1.0, 3, True, 12, None)
add("complex_huge", [v * 2.0**400 for v in xs], 1.0, 3,
    "16 complex samples times 2^400, order 3, modified: the density times 2^800",
    modified=True, nfft=12, expected={**base, "psd": [v * 2.0**800 for v in base["psd"]]})
add("complex_tiny", [v * 2.0**-400 for v in xs], 1.0, 3,
    "the same samples times 2^-400: the density times 2^-800",
    modified=True, nfft=12, expected={**base, "psd": [v * 2.0**-800 for v in base["psd"]]})
assert min(base["psd"]) > 2.0**-15
add("complex_overflow", [v * 2.0**520 for v in xs], 1.0, 3,
    "the same samples times 2^520: the density, 2^1040 times values above 2^-15, is +inf",
    modified=True, nfft=12, expected={**base, "psd": ["inf"] * len(base["psd"])})


def err(cid, why, **args):
    cases.append({"id": f"covariance_method_psd.{cid}", "op": "covariance_method_psd",
                  "args": args, "error": "invalid_argument", "source": why})


ok = {"samples": [1.0, 2.0, -1.0, 0.5, 3.0], "sample_rate": 1.0, "order": 2}
err("order_zero", "order must be at least 1", **{**ok, "order": 0})
err("too_few_errors", "N = 4, order 2: 2 equations, not more than 2",
    **{**ok, "samples": [1.0, 2.0, -1.0, 0.5]})
err("too_few_errors_modified", "N = 3, order 2, modified: 2 equations, not more than 2",
    **{**ok, "samples": [1.0, 2.0, -1.0], "modified": True})
err("nfft_too_small", "nfft must be at least order + 1", **{**ok, "nfft": 2})
err("zero_rate", "sample_rate must be positive", **{**ok, "sample_rate": 0.0})
err("all_zero", "the error energy is 0", **{**ok, "samples": [0.0] * 5})
err("nan_sample", "samples must be finite", **{**ok, "samples": [1.0, "nan", 2.0, 0.0, 1.0]})
err("zero_column", "x = [1, 0, 0, 0, 0], order 2: the column of x[n-1] is all 0",
    **{**ok, "samples": [1.0, 0.0, 0.0, 0.0, 0.0]})
err("zero_error", "x = [2, 0, 0, 0], order 1: a1 = 0 fits every equation exactly",
    **{**ok, "samples": [2.0, 0.0, 0.0, 0.0], "order": 1})

# ADR 0900: a case above again with the rate past 2^+-200; the samples (or the error) and the
# rate scaled by powers of 2, so the PSD is the base case's times a power of 2, exactly
def _rate_scaled(base, cid, ks, kf):
    c = json.loads(json.dumps(next(c for c in cases if c["id"] == base)))
    a = c["args"]
    if "samples" in a:
        a["samples"] = [math.ldexp(v, ks) for v in a["samples"]]
        kp, what = 2 * ks - kf, f"the samples times 2^{ks}"
    else:
        a["error"] = math.ldexp(a["error"], ks)
        kp, what = ks - kf, f"the error times 2^{ks}"
    a["sample_rate"] = math.ldexp(a["sample_rate"], kf)
    c["id"] = base.split(".")[0] + "." + cid
    c["expected"] = {"psd": [math.ldexp(v, kp) for v in c["expected"]["psd"]]}
    c["tol"] = {"abs": math.ldexp(c["tol"]["abs"], kp), "rel": c["tol"]["rel"]}
    c["source"] = (f"{base} with {what} and the rate times 2^{kf}: the PSD is proportional to "
                   f"the {'samples squared' if 'samples' in a else 'error'} over the rate, so it "
                   f"is {base}'s times 2^{kp}, exactly; 1/fs is past the doubles (ADR 0900)")
    cases.append(c)


_rate_scaled("covariance_method_psd.three_samples", "rate_tiny", -540, -1060)
_rate_scaled("covariance_method_psd.three_samples", "rate_huge", 500, 1012)

doc = {
    "schema": 1,
    "suite": "covariance_method_psd",
    "description": "Covariance-method AR PSD (conventions: covariance-method AR PSD; ADR 0680).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "covariance_method_psd.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/covariance_method_psd.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
