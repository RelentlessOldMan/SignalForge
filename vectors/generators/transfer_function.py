"""Writes vectors/cases/transfer_function.json, stdlib only.

Transfer function H1 (conventions: Transfer function (H1); ADR 0193): over Welch's segments,
H[k] = sum conj X_s Y_s / sum |X_s|^2 per one-sided bin, complex NaN where the denominator is 0.
Expected values are hand DFTs worked in each source, each checked here against a direct DFT of
the segments.

Run from the repo root: python vectors/generators/transfer_function.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import cmath
import json
import math
import pathlib
import sys

TOL = {"abs": 1e-12, "rel": 1e-12}
cases = []


def direct(x, y, n, noverlap):
    step = n - noverlap
    m = n // 2 + 1
    sxy = [0j] * m
    sxx = [0.0] * m
    for s in range((len(x) - n) // step + 1):
        def spec(v):
            seg = v[s * step : s * step + n]
            return [sum(seg[i] * cmath.exp(-2j * math.pi * k * i / n) for i in range(n))
                    for k in range(m)]
        fx, fy = spec(x), spec(y)
        for k in range(m):
            sxy[k] += fx[k].conjugate() * fy[k]
            sxx[k] += abs(fx[k]) ** 2
    return [sxy[k] / sxx[k] if sxx[k] > 1e-20 else complex(math.nan, math.nan) for k in range(m)]


def nan_or(v):
    return "nan" if math.isnan(v) else v


def add(cid, x, y, fs, nperseg, noverlap, response, segs, why):
    got = direct(x, y, nperseg, noverlap)
    for g, h in zip(got, response):
        assert (cmath.isnan(g) and cmath.isnan(h)) or abs(g - h) < 1e-12, (cid, got)
    cases.append({"id": f"transfer_function.{cid}", "op": "transfer_function",
                  "args": {"x": x, "y": y, "sample_rate": fs, "nperseg": nperseg,
                           "noverlap": noverlap, "window": "rectangular"},
                  "expected": {"frequencies": [k * fs / nperseg for k in range(nperseg // 2 + 1)],
                               "response": {"re": [nan_or(h.real) for h in response],
                                            "im": [nan_or(h.imag) for h in response]},
                               "num_segments": segs},
                  "tol": TOL, "source": why})


add("fir_impulse", [1.0, 0.0, 0.0, 0.0], [0.5, 0.25, 0.0, 0.0], 4.0, 4, 0,
    [0.75 + 0j, 0.5 - 0.25j, 0.25 + 0j], 1,
    "x = delta, y = h = [0.5, 0.25]: X = 1, so H = DFT(h) = 0.5 + 0.25 e^{-j pi k/2}: k = 0: "
    "0.75; k = 1: 0.5 - 0.25j; k = 2: 0.25")
add("scaled", [1.0, 2.0, 3.0, 4.0], [-2.0, -4.0, -6.0, -8.0], 2.0, 2, 0, [-2 + 0j, -2 + 0j], 2,
    "y = -2x, two segments [1, 2], [3, 4]: X = [3, -1], [7, -1], all non-zero, so H = -2")
add("cancelling", [1.0, 0.0, 0.0, 1.0], [1.0, 0.0, 1.0, 0.0], 2.0, 2, 0, [1 + 0j, 0j], 2,
    "X = [1, 1], [1, -1]; Y = [1, 1] twice. Bin 0: (1 + 1)/(1 + 1) = 1; bin 1: (1 - 1)/2 = 0")
add("zero_bin", [1.0, 1.0], [1.0, 0.0], 2.0, 2, 0, [0.5 + 0j, complex(math.nan, math.nan)], 1,
    "X = [2, 0], Y = [1, 1]: bin 0: 2/4 = 0.5; bin 1: Sxx = 0, NaN")


def err(cid, x, y, why, **extra):
    args = {"x": x, "y": y, "sample_rate": 1.0}
    args.update(extra)
    cases.append({"id": f"transfer_function.{cid}", "op": "transfer_function", "args": args,
                  "error": "invalid_argument", "source": why})


err("lengths", [1.0, 2.0], [1.0], "x and y differ in length")
err("nan", [1.0, 2.0], ["nan", 2.0], "not finite")
err("zero_rate", [1.0, 2.0], [1.0, 2.0], "sample_rate must be positive", sample_rate=0.0)
err("long_segment", [1.0, 2.0], [1.0, 2.0], "fewer samples than nperseg", nperseg=3)

def scaled(cid, base, kx, ky, out, why):
    """The hand-derived case ``base`` with x times 2^kx and y times 2^ky, exactly; ``out`` maps
    each expected field to the power of 2 it scales by (ADR 0655)."""
    def sc(v, k):
        if isinstance(v, dict):
            return {p: sc(v[p], k) for p in v}
        if isinstance(v, list):
            return [sc(u, k) for u in v]
        return v if isinstance(v, str) else math.ldexp(v, k)
    c = json.loads(json.dumps(next(c for c in cases if c["id"].endswith("." + base))))
    c["id"] = c["id"].rsplit(".", 1)[0] + "." + cid
    c["args"]["x"] = sc(c["args"]["x"], kx)
    c["args"]["y"] = sc(c["args"]["y"], ky)
    for key, k in out.items():
        c["expected"][key] = sc(c["expected"][key], k)
    if out:
        c["tol"] = {"abs": math.ldexp(1e-12, next(iter(out.values()))), "rel": 1e-12}
    c["source"] = why
    cases.append(c)

scaled("fir_impulse_tiny", "fir_impulse", -600, -600, {"response": 0},
       "fir_impulse with x and y times 2^-600: Sxx = 2^-1200 is below the doubles, but H = Sxy / "
       "Sxx does not change: 0.75, 0.5 - 0.25j, 0.25")
scaled("scaled_apart", "scaled", 600, -400, {"response": -1000},
       "scaled with x times 2^600 and y times 2^-400: Sxx is past the doubles; H = -2 * 2^-400 / "
       "2^600 = -2^-999")

doc = {
    "schema": 1,
    "suite": "transfer_function",
    "description": "Transfer function H1 (conventions: Transfer function (H1); ADR 0193).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "transfer_function.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/transfer_function.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
