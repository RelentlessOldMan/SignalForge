"""Writes vectors/cases/blackman_tukey_psd.json, stdlib only.

Blackman-Tukey PSD (conventions: Blackman-Tukey PSD; ADR 0681). Each case forms the biased
autocorrelation r_l = sum_n x[n+l] conj(x[n]) / N for l = 0 ... L as plain sums, r_-l = conj(r_l),
the symmetric window of length 2L + 1 from its cosine-sum definition (Kaiser from a power series
for I0), and P_k = Re sum_l w_l r_l e^(-2 pi i l k/M) / fs with cmath. enbw_hz = fs w_0 / sum w.
Pinned by hand: an impulse gives r = [1/N, 0, ...], a flat density w_0/(N fs); the rectangular
window at L = N - 1, M = 2N - 1 gives |X_k|^2/(N fs), the periodogram; x = [1, 2] with L = 1,
hann (w = [0, 1, 0]) is flat at r_0 = 5/2.

Run from the repo root: python vectors/generators/blackman_tukey_psd.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import cmath
import json
import math
import pathlib
import random
import sys

COSINE_SUMS = {
    "rectangular": (1.0,),
    "hann": (0.5, 0.5),
    "hamming": (0.54, 0.46),
    "blackman": (0.42, 0.5, 0.08),
    "blackman_harris": (0.35875, 0.48829, 0.14128, 0.01168),
    "flattop": (0.21557895, 0.41663158, 0.277263158, 0.083578947, 0.006947368),
}
cases = []


def i0(v):
    total, term, k = 1.0, 1.0, 0
    while term > 1e-18 * total:
        k += 1
        term *= (v / (2 * k)) ** 2
        total += term
    return total


def sym_window(name, n, beta):
    if n == 1:
        return [1.0]
    d = n - 1
    if name == "kaiser":
        return [i0(beta * math.sqrt(max(0.0, 1 - (2 * i / d - 1) ** 2))) / i0(beta)
                for i in range(n)]
    return [sum((-1) ** k * a * math.cos(2 * math.pi * k * i / d)
                for k, a in enumerate(COSINE_SUMS[name])) for i in range(n)]


def density(x, fs, lag, window, beta, nfft, one_sided):
    is_complex = any(isinstance(v, complex) for v in x)
    side = (not is_complex) if one_sided is None else one_sided
    x = [complex(v) for v in x]
    n = len(x)
    m = 2 * lag + 1 if nfft is None else nfft
    r = [sum(x[i + l] * x[i].conjugate() for i in range(n - l)) / n for l in range(lag + 1)]
    w = sym_window(window, 2 * lag + 1, beta)
    two = []
    for k in range(m):
        s = w[lag] * r[0]
        for l in range(1, lag + 1):
            s += w[lag + l] * r[l] * cmath.exp(-2j * math.pi * l * k / m)
            s += w[lag - l] * r[l].conjugate() * cmath.exp(2j * math.pi * l * k / m)
        two.append(s.real / fs)
    if side:
        top = m // 2
        psd = [two[k] * (1 if k == 0 or (m % 2 == 0 and k == top) else 2) for k in range(top + 1)]
        freqs = [k * fs / m for k in range(top + 1)]
    else:
        order = [(i + m - m // 2) % m for i in range(m)]
        psd = [two[k] for k in order]
        freqs = [(k if k <= (m - 1) // 2 else k - m) * fs / m for k in order]
    return {"frequencies": freqs, "psd": psd, "sample_rate": fs, "nperseg": n, "num_segments": 1,
            "one_sided": side, "bin_width": fs / m, "enbw_hz": fs * w[lag] / sum(w), "nfft": m}


def args_of(x, fs, lag, window, beta, nfft, one_sided):
    is_complex = any(isinstance(v, complex) for v in x)
    args = {"samples": ({"re": [complex(v).real for v in x], "im": [complex(v).imag for v in x]}
                        if is_complex else x),
            "sample_rate": fs, "max_lag": lag}
    if window != "hann":
        args["window"] = window
    if beta is not None:
        args["beta"] = beta
    if nfft is not None:
        args["nfft"] = nfft
    if one_sided is not None:
        args["one_sided"] = one_sided
    return args


def add(cid, x, fs, lag, why, window="hann", beta=None, nfft=None, one_sided=None,
        expected=None):
    exp = expected or density(x, fs, lag, window, beta, nfft, one_sided)
    big = max((abs(v) for v in exp["psd"] if isinstance(v, float)), default=0.0)
    cases.append({"id": f"blackman_tukey_psd.{cid}", "op": "blackman_tukey_psd",
                  "args": args_of(x, fs, lag, window, beta, nfft, one_sided),
                  "expected": exp, "tol": {"abs": 1e-12 * big, "rel": 1e-9}, "source": why})


add("impulse_flat", [0.0, 0.0, 3.0, 0.0], 1.0, 2,
    "x = 3 delta[n-2], N = 4: r = [9/4, 0, 0], hann w_0 = 1: flat 9/4, one-sided 9/2 inside")
add("two_samples_hann", [1.0, 2.0], 2.0, 1,
    "x = [1, 2], L = 1, hann w = [0, 1, 0]: two-sided flat r_0/fs = (5/2)/2 = 5/4",
    one_sided=False)
add("rectangular_negative", [1.0, 1.0, 1.0], 1.0, 1,
    "x = [1, 1, 1], L = 1, rectangular: r = [1, 2/3], P = 1 + (4/3) cos(2 pi k/4) = "
    "[-1/3, 1, 7/3, 1] shifted: negative at Nyquist, not clipped",
    window="rectangular", nfft=4, one_sided=False)
x = [1.0, -2.0, 0.5, 3.0]
add("rectangular_periodogram", x, 1.0, 3,
    "rectangular, L = N - 1 = 3, M = 7: |X_k|^2/N, the periodogram on the padded DFT",
    window="rectangular")
rng = random.Random(1)
x = [round(rng.uniform(-2, 2), 3) for _ in range(16)]
add("hann_default", x, 1.0, 5, "16 samples, L = 5, hann, M = 11 (default 2L + 1), one-sided")
add("hamming_even_nfft", x, 1.0, 5, "hamming, M = 16: Nyquist bin not doubled",
    window="hamming", nfft=16)
add("blackman_lag_zero", x, 1.0, 0, "L = 0: flat r_0/fs; blackman of length 1 is [1]",
    window="blackman", nfft=4)
add("blackman_harris", x, 4.0, 7, "blackman_harris, L = 7, fs = 4, M = 20",
    window="blackman_harris", nfft=20)
add("flattop", x, 1.0, 6, "flattop, L = 6, M = 13 (default)", window="flattop")
add("kaiser", x, 1.0, 6, "kaiser beta 8, L = 6, M = 32", window="kaiser", beta=8.0, nfft=32)
add("kaiser_beta_zero", x, 1.0, 4, "kaiser beta 0 is rectangular", window="kaiser", beta=0.0)
add("full_lag", x, 1.0, 15, "L = N - 1 = 15, hann, M = 31")
x = [2 * math.cos(2 * math.pi * 0.11 * k + 0.3) + 0.3 * (rng.random() - 0.5) for k in range(48)]
add("real_tone_hz", x, 100.0, 12, "real cosine at 11 Hz and noise, fs 100, L = 12, M = 64",
    nfft=64)
add("two_sided_real", [1.0, 2.0, 3.0, -1.0, 0.5], 3.0, 2,
    "real input, one_sided = false: shifted bins, an even density", nfft=6, one_sided=False)
xc = [complex(rng.uniform(-1, 1), rng.uniform(-1, 1)) for _ in range(10)]
add("complex_hann", xc, 4.0, 3, "10 complex samples, L = 3, hann, M = 8, shifted", nfft=8)
add("complex_blackman_odd", xc, 4.0, 4, "complex, blackman, L = 4, M = 9 (default), shifted",
    window="blackman")
base = density(xc, 1.0, 3, "hamming", None, 12, None)
add("complex_huge", [v * 2.0**400 for v in xc], 1.0, 3,
    "complex samples times 2^400, hamming, L = 3: the density times 2^800",
    window="hamming", nfft=12, expected={**base, "psd": [v * 2.0**800 for v in base["psd"]]})
add("complex_tiny", [v * 2.0**-400 for v in xc], 1.0, 3,
    "the same samples times 2^-400: the density times 2^-800",
    window="hamming", nfft=12, expected={**base, "psd": [v * 2.0**-800 for v in base["psd"]]})
assert min(base["psd"]) > 2.0**-15
add("complex_overflow", [v * 2.0**520 for v in xc], 1.0, 3,
    "the same samples times 2^520: the density, 2^1040 times values above 2^-15, is +inf",
    window="hamming", nfft=12, expected={**base, "psd": ["inf"] * len(base["psd"])})
add("all_zero", [0.0] * 5, 1.0, 2, "all-zero samples: an all-zero density",
    expected={**density([0.0] * 5, 1.0, 2, "hann", None, None, None)})


def err(cid, why, **args):
    cases.append({"id": f"blackman_tukey_psd.{cid}", "op": "blackman_tukey_psd",
                  "args": args, "error": "invalid_argument", "source": why})


ok = {"samples": [1.0, 2.0, -1.0, 0.5], "sample_rate": 1.0, "max_lag": 2}
err("lag_too_big", "max_lag must be at most N - 1", **{**ok, "max_lag": 4})
err("lag_negative", "max_lag must not be negative", **{**ok, "max_lag": -1})
err("nfft_too_small", "nfft must be at least 2 max_lag + 1", **{**ok, "nfft": 4})
err("zero_rate", "sample_rate must be positive", **{**ok, "sample_rate": 0.0})
err("nan_sample", "samples must be finite", **{**ok, "samples": [1.0, "nan", 2.0, 0.0]})
err("empty", "samples must not be empty", **{**ok, "samples": [], "max_lag": 0})
err("kaiser_no_beta", "kaiser needs beta", **{**ok, "window": "kaiser"})
err("beta_not_kaiser", "beta applies to the kaiser window only", **{**ok, "beta": 2.0})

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


_rate_scaled("blackman_tukey_psd.impulse_flat", "rate_tiny", -540, -1060)
_rate_scaled("blackman_tukey_psd.impulse_flat", "rate_huge", 500, 1012)

doc = {
    "schema": 1,
    "suite": "blackman_tukey_psd",
    "description": "Blackman-Tukey PSD (conventions: Blackman-Tukey PSD; ADR 0681).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "blackman_tukey_psd.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/blackman_tukey_psd.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
