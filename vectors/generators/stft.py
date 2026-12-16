"""Writes vectors/cases/stft.json from the definitions, using only the Python standard library.

It does not import NumPy or SignalForge. Each row of the STFT is the DFT of the windowed segment
summed term by term at length nfft (the padded zeros contribute nothing to the sums). The inverse
is the weighted overlap-add of the conventions: each row's inverse DFT, summed term by term and
divided by nfft, cut to nperseg samples, weighted by the window, summed over the segments holding
each sample and divided by the sum of the squared weights (0 where that sum is 0). Windows are the
periodic cosine sums.

Run from the repo root: python vectors/generators/stft.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write (numbers
within 1e-14, since C math libraries can differ in the last bit).
"""

import cmath
import json
import math
import pathlib
import sys

TOL = {"abs": 1e-12, "rel": 1e-12}
COSINE_SUMS = {"rectangular": [1.0], "hann": [0.5, 0.5], "blackman": [0.42, 0.5, 0.08]}


def window(name, n):
    a = COSINE_SUMS[name]
    return [math.fsum((-1) ** k * c * math.cos(2 * math.pi * k * i / n) for k, c in enumerate(a))
            for i in range(n)]  # fmt: skip


def stft_rows(x, n, noverlap, name, nfft):
    w, step = window(name, n), n - noverlap
    return [[sum(w[j] * x[s * step + j] * cmath.exp(-2j * math.pi * k * j / nfft) for j in range(n))
             for k in range(nfft)]
            for s in range((len(x) - n) // step + 1)]  # fmt: skip


def istft(rows, n, noverlap, name):
    w, step, m = window(name, n), n - noverlap, len(rows[0])
    length = (len(rows) - 1) * step + n
    num, den = [0j] * length, [0.0] * length
    for s, row in enumerate(rows):
        y = [sum(row[k] * cmath.exp(2j * math.pi * k * j / m) for k in range(m)) / m for j in range(n)]
        for j in range(n):
            num[s * step + j] += w[j] * y[j]
            den[s * step + j] += w[j] * w[j]
    return [num[t] / den[t] if den[t] > 0 else 0j for t in range(length)]


def freqs(m, fs):
    return [(k if k <= (m - 1) // 2 else k - m) * fs / m for k in range(m)]


def cplx(z):
    return {"re": [v.real for v in z], "im": [v.imag for v in z]}


def stft_case(case_id, x, fs, n, noverlap=None, name="hann", nfft=None):
    ov = n // 2 if noverlap is None else noverlap
    m = n if nfft is None else nfft
    rows = stft_rows(x, n, ov, name, m)
    args = {"samples": cplx(x) if any(isinstance(v, complex) for v in x) else x,
            "sample_rate": fs, "nperseg": n}  # fmt: skip
    if noverlap is not None:
        args["noverlap"] = noverlap
    if name != "hann":
        args["window"] = name
    if nfft is not None:
        args["nfft"] = nfft
    step = n - ov
    expected = {"values": [cplx(r) for r in rows], "frequencies": freqs(m, fs),
                "times": [(s * step + n / 2) / fs for s in range(len(rows))],
                "nperseg": n, "noverlap": ov, "nfft": m, "num_segments": len(rows)}  # fmt: skip
    return {"id": case_id, "op": "stft", "args": args, "expected": expected, "tol": TOL,
            "source": "the defining sums: each windowed segment's DFT term by term at length nfft"}  # fmt: skip


def istft_case(case_id, rows, n, noverlap=None, name="hann", source=None):
    ov = n // 2 if noverlap is None else noverlap
    args = {"values": [cplx(r) for r in rows], "nperseg": n}
    if noverlap is not None:
        args["noverlap"] = noverlap
    if name != "hann":
        args["window"] = name
    return {"id": case_id, "op": "istft", "args": args, "expected": cplx(istft(rows, n, ov, name)),
            "tol": TOL, "source": source or "the weighted overlap-add of the conventions, each "
            "row's inverse DFT summed term by term"}  # fmt: skip


def err(case_id, op, args, why):
    return {"id": case_id, "op": op, "args": args, "error": "invalid_argument",
            "source": why}  # fmt: skip


real = [math.sin(0.9 * i) + 0.25 * i - 0.01 * i * i for i in range(20)]
comp = [complex(math.cos(0.3 * i + 0.2), math.sin(0.7 * i) - 0.5) for i in range(23)]
hand_rows = [[3 + 0j, -1 + 0j], [7 + 0j, -1 + 0j]]

cases = [
    {"id": "stft.rows_by_hand", "op": "stft",
     "args": {"samples": [1.0, 2.0, 3.0, 4.0], "sample_rate": 1.0, "nperseg": 2, "noverlap": 0,
              "window": "rectangular"},
     "expected": {"values": [cplx(r) for r in hand_rows], "frequencies": [0.0, -0.5],
                  "times": [1.0, 3.0], "num_segments": 2, "nfft": 2, "noverlap": 0},
     "tol": TOL, "source": "by hand: segments [1,2] and [3,4]; sums 3 and 7, differences -1, -1; "
     "bins at 0 and -fs/2; centers at samples 1 and 3"},
    stft_case("stft.real_hann_default_overlap", real, 2.0, 8),
    stft_case("stft.complex_blackman_padded", comp, 4.0, 8, noverlap=5, name="blackman", nfft=11),
    stft_case("stft.one_segment", real[:6], 1.0, 6, name="rectangular"),
    {"id": "istft.rows_by_hand", "op": "istft",
     "args": {"values": [cplx(r) for r in hand_rows], "nperseg": 2, "noverlap": 0,
              "window": "rectangular"},
     "expected": cplx([1, 2, 3, 4]), "tol": TOL,
     "source": "by hand: the inverse DFT of [3,-1] is [1,2] and of [7,-1] is [3,4]; weights 1"},
    istft_case("istft.inverts_hann", stft_rows(comp, 8, 4, "hann", 8), 8,
               source="the weighted overlap-add of the STFT of the samples, each by its defining "
               "sums: the samples back, and 0 at sample 0, where the periodic Hann weight is 0"),
    istft_case("istft.padded_rows", stft_rows(real, 6, 2, "hann", 9), 6, noverlap=2),
    istft_case("istft.modified_rows", [[1 + 2j, -1j, 0.5, 2 - 1j, 0j],
                                       [0.25j, 1.0, -2 + 1j, 0j, 1 - 1j],
                                       [-1 + 0j, 3j, 0.5 + 0.5j, -0.75, 2 + 0j]], 4, noverlap=1),
    {"id": "stft.rate_tiny", "op": "stft",
     "args": {"samples": [1.0, 2.0, 3.0, 4.0], "sample_rate": 2.0**-1040, "nperseg": 2,
              "noverlap": 0, "window": "rectangular"},
     "expected": {"values": [cplx(r) for r in hand_rows], "frequencies": [0.0, -(2.0**-1041)],
                  "times": ["inf", "inf"]},
     "tol": TOL, "source": "stft.rows_by_hand at fs 2^-1040: the same rows, bins at 0 and -fs/2; "
     "the centers 1/fs and 3/fs are past the doubles, +inf (ADR 0901)"},
    err("stft.nfft_below_nperseg", "stft",
        {"samples": [1.0, 2.0, 3.0], "sample_rate": 1.0, "nperseg": 2, "nfft": 1},
        "conventions: nfft is at least nperseg"),
    err("stft.nperseg_above_length", "stft", {"samples": [1.0, 2.0], "sample_rate": 1.0,
        "nperseg": 3}, "conventions: 1 <= nperseg <= L"),  # fmt: skip
    err("istft.rows_shorter_than_nperseg", "istft",
        {"values": [cplx([1j, 2]), cplx([3, 4j])], "nperseg": 3},
        "conventions: each row has at least nperseg bins"),
    err("istft.noverlap_equals_nperseg", "istft",
        {"values": [cplx([1, 2]), cplx([3, 4])], "nperseg": 2, "noverlap": 2},
        "conventions: 0 <= noverlap < nperseg"),
    err("istft.no_rows", "istft", {"values": [], "nperseg": 2},
        "conventions: at least one row"),
    err("istft.ragged_rows", "istft",
        {"values": [cplx([1, 2, 3]), cplx([3, 4])], "nperseg": 2},
        "conventions: the rows have one length"),
]
# the hand case's inverse, recomputed by the definition, must agree
assert all(abs(a - b) < 1e-12 for a, b in zip(istft(hand_rows, 2, 0, "rectangular"), [1, 2, 3, 4]))

doc = {
    "schema": 1,
    "suite": "stft",
    "description": "Short-time Fourier transform and its weighted overlap-add inverse "
    "(conventions: Spectra, Short-time Fourier transform; ADR 0684).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "stft.json"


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
        sys.exit(f"{out} is out of date: run python vectors/generators/stft.py")
    print(f"{out} is up to date")
    sys.exit(0)
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
out.write_text(head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n", encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
