"""Writes vectors/cases/spectral_kurtosis.json, stdlib only.

Spectral kurtosis (conventions: Spectral kurtosis; ADR 0918): over Welch's segments, with X_s[k]
the DFT of windowed (and detrended) segment s,
SK[k] = S sum_s |X_s[k]|^4 / (sum_s |X_s[k]|^2)^2 - 2, NaN where the denominator is 0; one-sided
bins for real input, every bin in shifted order for complex input.

The impulse cases are worked by hand: an impulse of size a in a segment gives |X[k]| = |a w[m]|
in every bin. The others are a direct DFT of each segment, summed with math.fsum. Scaled copies
of one signal by 2^700 and 2^-700 expect the unscaled values, since SK is a ratio.

Run from the repo root: python vectors/generators/spectral_kurtosis.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import cmath
import json
import math
import pathlib
import sys

TOL = {"abs": 1e-12, "rel": 1e-12}
cases = []


def window(name, n):
    if name == "hann":
        return [0.5 - 0.5 * math.cos(2 * math.pi * i / n) for i in range(n)]
    if name == "hamming":
        return [0.54 - 0.46 * math.cos(2 * math.pi * i / n) for i in range(n)]
    return [1.0] * n


def direct(x, nperseg, noverlap, win, detrend="none", nfft=None):
    n, m = nperseg, nfft or nperseg
    step = n - noverlap
    w = window(win, n)
    is_complex = any(isinstance(v, complex) for v in x)
    bins = (
        list(range(m // 2 + 1))
        if not is_complex
        else [(i - m // 2) % m for i in range(m)]
    )
    count = (len(x) - n) // step + 1
    p2 = [[] for _ in bins]
    p4 = [[] for _ in bins]
    for s in range(count):
        seg = x[s * step : s * step + n]
        if detrend != "none":
            mu = sum(seg) / n
            seg = [v - mu for v in seg]
            if detrend == "linear" and n > 1:
                t = [i - (n - 1) / 2 for i in range(n)]
                slope = sum(a * b for a, b in zip(t, seg)) / sum(a * a for a in t)
                seg = [v - a * slope for v, a in zip(seg, t)]
        for j, k in enumerate(bins):
            terms = [
                seg[i] * w[i] * cmath.exp(-2j * math.pi * k * i / m) for i in range(n)
            ]
            z = complex(
                math.fsum(t.real for t in terms), math.fsum(t.imag for t in terms)
            )
            q = z.real * z.real + z.imag * z.imag
            p2[j].append(q)
            p4[j].append(q * q)
    out = []
    for a, b in zip(p2, p4):
        d = math.fsum(a)
        out.append(math.nan if d == 0 else count * math.fsum(b) / (d * d) - 2)
    freqs = [(k if k <= (m - 1) // 2 or not is_complex else k - m) / m for k in bins]
    return out, freqs, count


def add(
    cid,
    x,
    fs,
    nperseg,
    noverlap,
    win,
    why,
    detrend="none",
    nfft=None,
    values=None,
    like=None,
):
    got, freqs, count = direct(like or x, nperseg, noverlap, win, detrend, nfft)
    if values is not None:
        assert all(abs(g - h) < 1e-12 for g, h in zip(got, values, strict=True)), (
            cid,
            got,
        )
    for g in got:
        assert math.isnan(g) or g >= -2, (cid, g)
    args = {
        "samples": x,
        "sample_rate": fs,
        "nperseg": nperseg,
        "noverlap": noverlap,
        "window": win,
    }
    if any(isinstance(v, complex) for v in x):
        args["samples"] = {
            "re": [complex(v).real for v in x],
            "im": [complex(v).imag for v in x],
        }
    if detrend != "none":
        args["detrend"] = detrend
    if nfft is not None:
        args["nfft"] = nfft
    cases.append(
        {
            "id": f"spectral_kurtosis.{cid}",
            "op": "spectral_kurtosis",
            "args": args,
            "expected": {
                "frequencies": [f * fs for f in freqs],
                "values": ["nan" if math.isnan(v) else v for v in got],
                "num_segments": count,
            },
            "tol": TOL,
            "source": why,
        }
    )


add(
    "impulses",
    [1.0, 0, 0, 0, 0, 0, 2.0, 0, 0, -3.0, 0, 0],
    4.0,
    4,
    0,
    "rectangular",
    "by hand: impulses of 1, 2 and -3, one per segment, so |X| = 1, 2, 3 in every bin and "
    "SK = 3 (1 + 16 + 81) / (1 + 4 + 9)^2 - 2 = -1/2",
    values=[-0.5] * 3,
)
add(
    "equal_impulses",
    [0, 5.0, 0, 0, 0, 5.0, 0, 0],
    1.0,
    4,
    0,
    "hann",
    "by hand: the same impulse at the same place in both segments, |X| = 5 w[1] = 2.5 in every "
    "bin, so SK = 2 * 2 / 4 - 2 = -1: a constant envelope",
    values=[-1.0] * 3,
)
add(
    "one_segment",
    [1.0, -2.0, 0.5, 3.0, 0.25, -1.0],
    6.0,
    6,
    0,
    "rectangular",
    "by hand: one segment, so SK = |X|^4 / |X|^4 - 2 = -1 in every bin where X is not 0",
    values=[-1.0] * 4,
)
x = [math.sin(0.9 * i * i) + 0.3 * math.cos(2.1 * i) for i in range(40)]
add("hann_overlap", x, 1000.0, 8, 4, "hann", "direct DFT of each segment")
add(
    "hamming_odd",
    x[:33],
    3.0,
    7,
    2,
    "hamming",
    "direct DFT of each segment; odd length",
)
add(
    "nfft",
    x[:24],
    2.0,
    6,
    3,
    "hann",
    "direct DFT of each segment, zero-padded to 10",
    nfft=10,
)
add(
    "constant_detrend",
    [v + 4.0 for v in x[:30]],
    1.0,
    6,
    3,
    "hann",
    "direct DFT of each segment after removing its mean",
    detrend="constant",
)
add(
    "linear_detrend",
    [v + 0.5 * i for i, v in enumerate(x[:30])],
    1.0,
    6,
    3,
    "hann",
    "direct DFT of each segment after removing its least-squares line",
    detrend="linear",
)
z = [complex(math.cos(0.7 * i * i), math.sin(1.3 * i) - 0.2) for i in range(30)]
add("complex", z, 8.0, 6, 2, "hann", "direct DFT of each segment; every bin, shifted")
add(
    "complex_odd",
    z[:27],
    8.0,
    5,
    0,
    "rectangular",
    "direct DFT of each segment; odd length",
)
base = x[:20]
add(
    "huge",
    [math.ldexp(v, 700) for v in base],
    1.0,
    4,
    2,
    "hann",
    "direct DFT of the samples over 2^700: SK is a ratio, so the unscaled values",
    like=base,
)
add(
    "tiny",
    [math.ldexp(v, -700) for v in base],
    1.0,
    4,
    2,
    "hann",
    "direct DFT of the samples over 2^-700: SK is a ratio, so the unscaled values",
    like=base,
)
add("zeros", [0.0] * 8, 1.0, 4, 0, "hann", "no power in any bin: NaN everywhere")

for cid, args, why in (
    (
        "samples_nan",
        {"samples": [1.0, "nan", 0.0, 1.0], "sample_rate": 1.0, "nperseg": 2},
        "a NaN sample",
    ),
    (
        "samples_inf",
        {"samples": [1.0, "inf", 0.0, 1.0], "sample_rate": 1.0, "nperseg": 2},
        "an infinite sample",
    ),
    (
        "rate_zero",
        {"samples": [1.0, 2.0], "sample_rate": 0.0, "nperseg": 2},
        "sample rate 0",
    ),
    (
        "nperseg_zero",
        {"samples": [1.0, 2.0], "sample_rate": 1.0, "nperseg": 0},
        "nperseg 0",
    ),
    (
        "nperseg_long",
        {"samples": [1.0, 2.0], "sample_rate": 1.0, "nperseg": 3},
        "fewer samples than nperseg",
    ),
    (
        "overlap",
        {"samples": [1.0, 2.0], "sample_rate": 1.0, "nperseg": 2, "noverlap": 2},
        "noverlap equal to nperseg",
    ),
    (
        "nfft_short",
        {"samples": [1.0, 2.0, 3.0], "sample_rate": 1.0, "nperseg": 3, "nfft": 2},
        "nfft below nperseg",
    ),
    (
        "detrend",
        {"samples": [1.0, 2.0], "sample_rate": 1.0, "nperseg": 2, "detrend": "cubic"},
        "an unknown detrend",
    ),
    (
        "nan_before_rate",
        {"samples": [1.0, "nan"], "sample_rate": 0.0, "nperseg": 2},
        "both bad: the samples checked first",
    ),
):
    cases.append(
        {
            "id": f"spectral_kurtosis.{cid}",
            "op": "spectral_kurtosis",
            "args": args,
            "error": "invalid_argument",
            "source": why,
        }
    )

doc = {
    "schema": 1,
    "suite": "spectral_kurtosis",
    "description": "Spectral kurtosis (conventions: Spectral kurtosis; ADR 0918).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "spectral_kurtosis.json"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(json.dumps(doc)):
        sys.exit(
            f"{out} is out of date: run python vectors/generators/spectral_kurtosis.py"
        )
    print(f"{out} is up to date")
    sys.exit(0)
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
out.write_text(
    head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n", encoding="utf-8", newline="\n"
)
print(f"wrote {out} ({len(cases)} cases)")
