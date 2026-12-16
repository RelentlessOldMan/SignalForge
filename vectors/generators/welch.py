"""Writes vectors/cases/welch.json from the definitions, using only the Python standard library.

It does not import NumPy or SignalForge. Each segment is detrended by the conventions' formulas
(the line fitted by solving the 2x2 normal equations directly), windowed, and transformed by the
DFT summed term by term at length nfft (the padded zeros contribute nothing to the sums); the powers are averaged by the mean or by the median divided by b(K), the
expected median of K unit-mean exponential values. b(K) is checked against a numerical integral
of the order-statistic densities. Windows are the periodic cosine sums.

Run from the repo root: python vectors/generators/welch.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write (numbers
within 1e-14, since C math libraries can differ in the last bit).
"""

import cmath
import json
import math
import pathlib
import statistics
import sys

TOL = {"abs": 1e-12, "rel": 1e-12}
COSINE_SUMS = {"rectangular": [1.0], "hann": [0.5, 0.5], "blackman": [0.42, 0.5, 0.08]}


def window(name, n):
    a = COSINE_SUMS[name]
    return [math.fsum((-1) ** k * c * math.cos(2 * math.pi * k * i / n) for k, c in enumerate(a))
            for i in range(n)]  # fmt: skip


def detrended(seg, how):
    n = len(seg)
    if how == "none":
        return seg
    if how == "constant":
        m = sum(seg) / n
        return [v - m for v in seg]
    # The line p + q*i minimizing sum |x[i] - p - q*i|^2: the 2x2 normal equations, solved by
    # Cramer's rule (the conventions centre the abscissa instead; the line is the same).
    s0, s1, s2 = n, sum(range(n)), sum(i * i for i in range(n))
    y0, y1 = sum(seg), sum(i * v for i, v in enumerate(seg))
    det = s0 * s2 - s1 * s1
    if det == 0:
        p, q = y0 / s0, 0
    else:
        p, q = (y0 * s2 - y1 * s1) / det, (s0 * y1 - s1 * y0) / det
    return [v - p - q * i for i, v in enumerate(seg)]


def exp_median_by_integral(k):
    """E[median of k unit exponentials] from the order-statistic densities, by Simpson's rule."""

    def order_mean(r):
        c = math.factorial(k) / (math.factorial(r - 1) * math.factorial(k - r))

        def f(x):
            e = math.exp(-x)
            return x * c * (1 - e) ** (r - 1) * e ** (k - r) * e

        n, hi = 40000, 60.0
        h = hi / n
        s = f(0) + f(hi) + 4 * math.fsum(f((i + 0.5) * h) for i in range(n))
        s += 2 * math.fsum(f(i * h) for i in range(1, n))
        return s * h / 6

    if k % 2 == 1:
        return order_mean(k // 2 + 1)
    return (order_mean(k // 2) + order_mean(k // 2 + 1)) / 2


def bias(k):
    b = math.fsum(1 / i for i in range(k // 2 + 1, k + 1))
    return b + 1 / k if k % 2 == 0 else b


for _k in range(1, 9):
    assert abs(bias(_k) - exp_median_by_integral(_k)) < 1e-10, _k


def rows(x, fs, n, noverlap, name, detrend, nfft=None):
    """Two-sided powers per segment, FFT order, at transform length m = nfft (zeros appended)."""
    m = n if nfft is None else nfft
    overlap = n // 2 if noverlap is None else noverlap
    step = n - overlap
    count = (len(x) - n) // step + 1
    w = window(name, n)
    scale = 1 / (fs * math.fsum(v * v for v in w))
    out = []
    for s in range(count):
        seg = detrended(list(x[s * step : s * step + n]), detrend)
        seg = [w[i] * seg[i] for i in range(n)]  # the m - n padded zeros add nothing to the sum
        out.append([abs(sum(seg[i] * cmath.exp(-2j * math.pi * k * i / m) for i in range(n))) ** 2
                    * scale for k in range(m)])  # fmt: skip
    return out, step, w, m


def fold(p, n, one_sided):
    if one_sided:
        m = n // 2 + 1
        last = m - 1 if n % 2 == 0 else m
        return [p[k] * (2 if 1 <= k < last else 1) for k in range(m)]
    return [p[(i - n // 2) % n] for i in range(n)]


def freqs(n, fs, one_sided):
    if one_sided:
        return [k * fs / n for k in range(n // 2 + 1)]
    return [(i - n // 2) * fs / n for i in range(n)]


def welch(x, fs, n, noverlap=None, window="hann", one_sided=None, detrend="none", average="mean",
          nfft=None):  # fmt: skip
    if one_sided is None:
        one_sided = not any(isinstance(v, complex) for v in x)
    r, _, w, m = rows(x, fs, n, noverlap, window, detrend, nfft)
    if average == "mean":
        p = [math.fsum(row[k] for row in r) / len(r) for k in range(m)]
    else:
        p = [statistics.median(row[k] for row in r) / bias(len(r)) for k in range(m)]
    s1, s2 = math.fsum(w), math.fsum(v * v for v in w)
    return {
        "frequencies": freqs(m, fs, one_sided),
        "psd": fold(p, m, one_sided),
        "sample_rate": fs,
        "nperseg": n,
        "nfft": m,
        "num_segments": len(r),
        "one_sided": one_sided,
        "bin_width": fs / m,
        "enbw_hz": n * s2 / s1**2 * fs / n,
    }


def spectrogram(x, fs, n, noverlap=None, name="hann", detrend="none", nfft=None):
    r, step, w, m = rows(x, fs, n, noverlap, name, detrend, nfft)
    s1, s2 = math.fsum(w), math.fsum(v * v for v in w)
    return {
        "frequencies": freqs(m, fs, True),
        "times": [(s * step + n / 2) / fs for s in range(len(r))],
        "psd": [fold(row, m, True) for row in r],
        "nperseg": n,
        "nfft": m,
        "num_segments": len(r),
        "bin_width": fs / m,
        "enbw_hz": n * s2 / s1**2 * fs / n,
    }


def cplx(z):
    return {"re": [v.real for v in z], "im": [v.imag for v in z]}


SRC = (
    "vectors/generators/welch.py (stdlib only): detrend by the normal equations, the DFT summed "
    "term by term, mean or median / b(K) with b(K) checked by integrating order-statistic densities"
)


def gen(case_id, x, fs, n, **kw):
    args = {"samples": cplx(x) if any(isinstance(v, complex) for v in x) else x,
            "sample_rate": fs, "nperseg": n, **kw}  # fmt: skip
    return {"id": case_id, "op": "welch_psd", "args": args,
            "expected": welch(x, fs, n, **kw), "tol": TOL, "source": SRC}  # fmt: skip


def hand(case_id, args, psd, why, op="welch_psd"):
    return {"id": case_id, "op": op, "args": args, "expected": {"psd": psd},
            "tol": TOL, "source": "by hand: " + why}  # fmt: skip


def err(case_id, args, why, op="welch_psd"):
    base = {"samples": [1.0, 2.0, 3.0, 4.0], "sample_rate": 1.0, "nperseg": 2}
    return {"id": case_id, "op": op, "args": {**base, **args}, "error": "invalid_argument",
            "source": why}  # fmt: skip


noisy = [math.sin(0.9 * i) + 0.4 * math.cos(2.3 * i * i % 7) + 0.05 * i for i in range(40)]
burst = [math.cos(2 * math.pi * 0.125 * i) + (6.0 if 17 <= i < 20 else 0.0) for i in range(48)]
chirp = [cmath.exp(1j * (0.4 * i + 0.03 * i * i)) + 0.2 + 0.01j * i for i in range(30)]
rect = {"window": "rectangular", "noverlap": 0}

cases = [
    hand("welch_psd.constant_detrend_removes_dc", {"samples": [3.0] * 8, "sample_rate": 1.0,
         "nperseg": 4, "detrend": "constant", **rect}, [0, 0, 0],
         "a constant minus its mean is zero in every segment"),
    hand("welch_psd.linear_detrend_removes_ramp", {"samples": [2.0 + 0.5 * i for i in range(8)],
         "sample_rate": 1.0, "nperseg": 4, "detrend": "linear"}, [0, 0, 0],
         "a line minus its least-squares line is zero in every segment"),
    hand("welch_psd.median_of_three", {"samples": [1.0, 1.0, 2.0, 2.0, 5.0, 5.0],
         "sample_rate": 1.0, "nperseg": 2, "average": "median", **rect}, [9.6, 0],
         "segments [1,1], [2,2], [5,5]: |X0|^2/(fs*sum w^2) = 4/2, 16/2, 100/2; the median 8 over "
         "b(3) = 1/2 + 1/3 = 5/6 is 9.6 (the mean would be 20); Nyquist is 0"),
    hand("welch_psd.median_of_two_is_the_mean", {"samples": [1.0, 1.0, 3.0, 3.0],
         "sample_rate": 1.0, "nperseg": 2, "average": "median", **rect}, [10, 0],
         "two segments: the median is the mean of 2 and 18, and b(2) = 1/2 + 1/2 = 1"),
    hand("welch_psd.median_nan_segment", {"samples": [1.0, 1.0, 2.0, "nan", 5.0, 5.0, 3.0, 3.0,
         4.0, 4.0], "sample_rate": 1.0, "nperseg": 2, "average": "median", **rect}, ["nan", "nan"],
         "a NaN sample makes its segment's powers NaN, and a median over values with a NaN is NaN "
         "(ADR 0889)"),
    hand("welch_psd.median_of_four", {"samples": [1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 10.0, 10.0],
         "sample_rate": 1.0, "nperseg": 2, "average": "median", **rect}, [15.6, 0],
         "DC powers 2, 8, 18, 200: the median (8 + 18)/2 = 13 over b(4) = 1/3 + 1/4 + 1/4 = 5/6"),
    gen("welch_psd.detrend_constant_hann", noisy, 100.0, 16, detrend="constant"),
    gen("welch_psd.detrend_linear_hann", noisy, 100.0, 16, detrend="linear"),
    gen("welch_psd.detrend_linear_odd_blackman", noisy, 1.0, 9, noverlap=3, window="blackman",
        detrend="linear"),
    gen("welch_psd.detrend_linear_one_sample", noisy[:5], 1.0, 1, noverlap=0, window="rectangular",
        detrend="linear"),
    gen("welch_psd.median_burst", burst, 8.0, 8, noverlap=0, average="median"),
    gen("welch_psd.median_overlap_even_count", burst, 8.0, 10, noverlap=5, average="median"),
    gen("welch_psd.median_and_detrend_two_sided", noisy, 2.0, 10, one_sided=False,
        detrend="constant", average="median"),
    gen("welch_psd.complex_detrend_linear", chirp, 1e3, 8, detrend="linear"),
    gen("welch_psd.complex_median", chirp, 1e3, 7, noverlap=2, window="blackman", average="median"),
    gen("welch_psd.mean_is_the_default", noisy, 1.0, 8, average="mean", detrend="none"),
    {"id": "spectrogram.detrend_linear", "op": "spectrogram",
     "args": {"samples": noisy, "sample_rate": 10.0, "nperseg": 10, "detrend": "linear"},
     "expected": spectrogram(noisy, 10.0, 10, detrend="linear"), "tol": TOL, "source": SRC},
    {"id": "spectrogram.detrend_constant_rect", "op": "spectrogram",
     "args": {"samples": noisy, "sample_rate": 1.0, "nperseg": 7, "noverlap": 2,
              "window": "rectangular", "detrend": "constant"},
     "expected": spectrogram(noisy, 1.0, 7, 2, "rectangular", "constant"), "tol": TOL,
     "source": SRC},
    hand("welch_psd.nfft_pads_two_samples", {"samples": [1.0, 1.0], "sample_rate": 1.0,
         "nperseg": 2, "window": "rectangular", "nfft": 4}, [2, 2, 0],
         "X[k] = 1 + e^(-j pi k/2) = 2, 1-j, 0, 1+j; |X|^2/(fs*sum w^2) = 2, 1, 0, 1; one-sided "
         "doubles bin 1. Sum of two-sided * fs/M = 4/4 = 1 = mean power"),
    gen("welch_psd.nfft_hann_real", noisy, 100.0, 12, nfft=32),
    gen("welch_psd.nfft_odd_transform", noisy, 1.0, 8, noverlap=0, window="blackman", nfft=13),
    gen("welch_psd.nfft_equal_is_no_padding", noisy, 1.0, 8, nfft=8),
    gen("welch_psd.nfft_complex_median_linear", chirp, 1e3, 6, noverlap=1, nfft=16,
        average="median", detrend="linear"),
    gen("welch_psd.nfft_two_sided_real", noisy[:20], 5.0, 5, one_sided=False, nfft=9),
    {"id": "spectrogram.nfft_padded", "op": "spectrogram",
     "args": {"samples": noisy, "sample_rate": 4.0, "nperseg": 9, "noverlap": 4, "nfft": 20},
     "expected": spectrogram(noisy, 4.0, 9, 4, nfft=20), "tol": TOL, "source": SRC},
    hand("spectrogram.rows_by_hand", {"samples": [1.0, 1.0, 2.0, 2.0, 5.0, 5.0],
         "sample_rate": 1.0, "nperseg": 2, **rect}, [[2, 0], [8, 0], [50, 0]],
         "segments [1,1], [2,2], [5,5]: |X0|^2/(fs*sum w^2) = 4/2, 16/2, 100/2; Nyquist is 0",
         op="spectrogram"),
    err("welch_psd.nfft_below_nperseg", {"nfft": 1}, "nfft >= nperseg"),
    err("spectrogram.nfft_below_nperseg", {"nfft": 1}, "nfft >= nperseg", op="spectrogram"),
    err("welch_psd.unknown_detrend", {"detrend": "quadratic"}, "detrend is none, constant, linear"),
    err("welch_psd.unknown_average", {"average": "max"}, "average is mean or median"),
    err("spectrogram.unknown_detrend", {"detrend": "cubic"}, "detrend is none, constant, linear",
        op="spectrogram"),
]  # fmt: skip

# The hand values are also what the generator's sums give.
for c in cases:
    if not c["source"].startswith("by hand"):
        continue
    if "nan" in c["args"]["samples"]:
        continue  # NaN propagates; there are no sums to compare
    a = c["args"]
    if c["op"] == "spectrogram":
        got = spectrogram(a["samples"], a["sample_rate"], a["nperseg"], a["noverlap"], a["window"])
        flat = [v for row in got["psd"] for v in row]
        want = [v for row in c["expected"]["psd"] for v in row]
        assert all(abs(x - y) < 1e-12 for x, y in zip(flat, want, strict=True))
        continue
    got = welch(a["samples"], a["sample_rate"], a["nperseg"], a.get("noverlap"),
                a.get("window", "hann"), None, a.get("detrend", "none"), a.get("average", "mean"),
                a.get("nfft"))  # fmt: skip
    assert all(abs(x - y) < 1e-12 for x, y in zip(got["psd"], c["expected"]["psd"], strict=True))



def scaled(case_id, c, k, j):
    """Case ``c`` with the samples times 2^k and the rate times 2^j: the density is times
    2^(2k - j), exactly, though the squared samples leave the doubles (ADR 0683)."""
    def psd(v):
        return [psd(u) for u in v] if isinstance(v, list) else math.ldexp(v, 2 * k - j)

    a = c["args"] | {"samples": [math.ldexp(v, k) for v in c["args"]["samples"]],
                     "sample_rate": math.ldexp(c["args"]["sample_rate"], j)}  # fmt: skip
    tol = {"abs": math.ldexp(TOL["abs"], 2 * k - j), "rel": TOL["rel"]}
    return {"id": case_id, "op": c["op"], "args": a, "expected": {"psd": psd(c["expected"]["psd"])},
            "tol": tol, "source": f"{c['source']}; then the samples times 2^{k} and the rate times "
            f"2^{j}: the density times 2^{2 * k - j}"}  # fmt: skip


by_id = {c["id"]: c for c in cases}
cases += [
    scaled("welch_psd.median_of_three_tiny", by_id["welch_psd.median_of_three"], -600, -1000),
    scaled("welch_psd.nfft_pads_two_samples_huge", by_id["welch_psd.nfft_pads_two_samples"], 600,
           1000),
    scaled("spectrogram.rows_tiny", by_id["spectrogram.rows_by_hand"], -560, -1000),
]

# ADR 0899: a sample rate whose 1/(fs sum w^2) leaves the doubles
_r = {"nperseg": 4, "noverlap": 0, "window": "rectangular"}
cases += [
    {"id": "welch_psd.rate_tiny", "op": "welch_psd",
     "args": {"samples": [2.0**-100, 2.0**-100, 0.0, 0.0], "sample_rate": 2.0**-1040, **_r},
     "expected": {"frequencies": [0.0, 2.0**-1042, 2.0**-1041], "psd": [2.0**840, 2.0**840, 0.0],
                  "bin_width": 2.0**-1042, "enbw_hz": 2.0**-1042, "num_segments": 1},
     "tol": TOL, "source": "by hand: x = [2^-100, 2^-100, 0, 0], rectangular, one segment: |X|^2 = 2^-200 [4, 2, 0], scale 1/(4 fs) = 2^1038 at fs 2^-1040, bin 1 doubled: [2^840, 2^840, 0]; 1/(4 fs) itself is past the doubles (ADR 0899)"},
    {"id": "welch_psd.rate_huge", "op": "welch_psd",
     "args": {"samples": [2.0**500, 2.0**500, 0.0, 0.0], "sample_rate": 2.0**1022, **_r},
     "expected": {"frequencies": [0.0, 2.0**1020, 2.0**1021], "psd": [2.0**-22, 2.0**-22, 0.0],
                  "bin_width": 2.0**1020, "enbw_hz": 2.0**1020, "num_segments": 1},
     "tol": TOL, "source": "by hand: x = [2^500, 2^500, 0, 0], rectangular, one segment: |X|^2 = 2^1000 [4, 2, 0], scale 1/(4 fs) = 2^-1024 at fs 2^1022, bin 1 doubled: [2^-22, 2^-22, 0]; 4 fs itself is past the doubles (ADR 0899)"},
    {"id": "spectrogram.rate_tiny", "op": "spectrogram",
     "args": {"samples": [2.0**-100, 2.0**-100, 0.0, 0.0], "sample_rate": 2.0**-1040, **_r},
     "expected": {"psd": [[2.0**840, 2.0**840, 0.0]], "times": ["inf"]},
     "tol": TOL, "source": "by hand: x = [2^-100, 2^-100, 0, 0], rectangular, one segment: |X|^2 = 2^-200 [4, 2, 0], scale 1/(4 fs) = 2^1038 at fs 2^-1040, bin 1 doubled: [2^840, 2^840, 0]; 1/(4 fs) itself is past the doubles (ADR 0899); the time (n/2)/fs = 2^1041 is past the doubles"},
    {"id": "spectrogram.rate_huge", "op": "spectrogram",
     "args": {"samples": [2.0**500, 2.0**500, 0.0, 0.0], "sample_rate": 2.0**1022, **_r},
     "expected": {"psd": [[2.0**-22, 2.0**-22, 0.0]], "times": [2.0**-1021]},
     "tol": TOL, "source": "by hand: x = [2^500, 2^500, 0, 0], rectangular, one segment: |X|^2 = 2^1000 [4, 2, 0], scale 1/(4 fs) = 2^-1024 at fs 2^1022, bin 1 doubled: [2^-22, 2^-22, 0]; 4 fs itself is past the doubles (ADR 0899); the time (n/2)/fs = 2^-1021"},
]  # fmt: skip

# ADR 0901: an ENBW in Hz whose enbw_bins * fs leaves the doubles though enbw_bins * fs / n does
# not; the periodic Hann window of 4 is [0, 1/2, 1, 1/2], sum 2, sum of squares 3/2, so
# enbw_bins = 4 (3/2) / 2^2 = 3/2, and at fs = 3 2^1022 the ENBW is (3/2) fs / 4 = 9 2^1019
_fs = 3 * 2.0**1022
_h = {"nperseg": 4, "noverlap": 0, "window": "hann"}
cases += [
    {"id": "welch_psd.enbw_huge", "op": "welch_psd",
     "args": {"samples": [0.0, 0.0, 0.0, 0.0], "sample_rate": _fs, **_h},
     "expected": {"frequencies": [0.0, _fs / 4, _fs / 2], "psd": [0.0, 0.0, 0.0],
                  "bin_width": _fs / 4, "enbw_hz": 9 * 2.0**1019, "num_segments": 1},
     "tol": TOL, "source": "by hand: zero samples, a zero density; the periodic Hann window of 4 "
     "has enbw_bins 4 (3/2) / 2^2 = 3/2, so the ENBW is (3/2) (3 2^1022) / 4 = 9 2^1019, "
     "though (3/2) fs is past the doubles (ADR 0901)"},
    {"id": "spectrogram.enbw_huge", "op": "spectrogram",
     "args": {"samples": [0.0, 0.0, 0.0, 0.0], "sample_rate": _fs, **_h},
     "expected": {"psd": [[0.0, 0.0, 0.0]], "times": [2 / _fs], "bin_width": _fs / 4,
                  "enbw_hz": 9 * 2.0**1019},
     "tol": TOL, "source": "by hand: zero samples, a zero density; the periodic Hann window of 4 "
     "has enbw_bins 4 (3/2) / 2^2 = 3/2, so the ENBW is (3/2) (3 2^1022) / 4 = 9 2^1019, "
     "though (3/2) fs is past the doubles (ADR 0901); the one center is at 2/fs"},
]

doc = {
    "schema": 1,
    "suite": "welch",
    "description": "Welch options: per-segment detrending, median averaging and zero padding "
    "(conventions: Spectra, PSD and Spectrogram).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "welch.json"


def same(a, b):
    if isinstance(a, dict) and isinstance(b, dict):
        return a.keys() == b.keys() and all(same(a[k], b[k]) for k in a)
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(same(x, y) for x, y in zip(a, b))
    if isinstance(a, int | float) and isinstance(b, int | float) and not isinstance(a, bool):
        return abs(a - b) <= 1e-14 * max(1.0, abs(b))
    return a == b


if "--check" in sys.argv[1:]:
    if not same(json.loads(out.read_text(encoding="utf-8")), json.loads(json.dumps(doc))):
        sys.exit(f"{out} is out of date: run python vectors/generators/welch.py")
    print(f"{out} is up to date")
    sys.exit(0)
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
out.write_text(head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n", encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
