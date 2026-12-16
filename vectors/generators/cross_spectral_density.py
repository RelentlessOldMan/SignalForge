"""Writes vectors/cases/cross_spectral_density.json, stdlib only.

Cross-spectral density (conventions: Cross-spectral density; ADR 0194): over Welch's segments,
Pxy[k] = d_k sum conj X_s Y_s / (K fs sum w^2), d_k = 2 except DC and (even M) Nyquist. Expected
values are hand DFTs worked in each source, each checked here against a direct DFT with the
rectangular window (sum w^2 = nperseg). Complex input, or one_sided false, gives the two-sided
sum conj X_s Y_s / (K fs sum w^2) over all bins, undoubled, in fftshift order (ADR 0196).

Run from the repo root: python vectors/generators/cross_spectral_density.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write.
"""

import cmath
import json
import math
import pathlib
import sys

TOL = {"abs": 1e-12, "rel": 1e-12}
cases = []


def direct(x, y, fs, n, noverlap):
    step = n - noverlap
    m = n // 2 + 1
    count = (len(x) - n) // step + 1
    sxy = [0j] * m
    for s in range(count):
        def spec(v):
            seg = v[s * step : s * step + n]
            return [sum(seg[i] * cmath.exp(-2j * math.pi * k * i / n) for i in range(n))
                    for k in range(m)]
        fx, fy = spec(x), spec(y)
        for k in range(m):
            sxy[k] += fx[k].conjugate() * fy[k]
    last = m - 1 if n % 2 == 0 else m
    return [sxy[k] / (count * fs * n) * (2 if 1 <= k < last else 1) for k in range(m)]


def add(cid, x, y, fs, nperseg, noverlap, csd, segs, why):
    got = direct(x, y, fs, nperseg, noverlap)
    assert all(abs(g - h) < 1e-12 for g, h in zip(got, csd)), (cid, got)
    cases.append({"id": f"cross_spectral_density.{cid}", "op": "cross_spectral_density",
                  "args": {"x": x, "y": y, "sample_rate": fs, "nperseg": nperseg,
                           "noverlap": noverlap, "window": "rectangular"},
                  "expected": {"frequencies": [k * fs / nperseg for k in range(nperseg // 2 + 1)],
                               "csd": {"re": [h.real for h in csd], "im": [h.imag for h in csd]},
                               "num_segments": segs},
                  "tol": TOL, "source": why})


add("fir_impulse", [1.0, 0.0, 0.0, 0.0], [0.5, 0.25, 0.0, 0.0], 4.0, 4, 0,
    [0.046875 + 0j, 0.0625 - 0.03125j, 0.015625 + 0j], 1,
    "x = delta, y = [0.5, 0.25]: conj X Y = Y = [0.75, 0.5 - 0.25j, 0.25]; scale 1/(1 * 4 * 4) = "
    "1/16, bin 1 doubled: [0.046875, 0.0625 - 0.03125j, 0.015625]")
add("same_signal", [1.0, 2.0, 0.0, -1.0], [1.0, 2.0, 0.0, -1.0], 1.0, 4, 0,
    [1 + 0j, 5 + 0j, 0j], 1,
    "y = x: X = [2, 1 - 3j, 0], |X|^2 = [4, 10, 0]; scale 1/(1 * 1 * 4), bin 1 doubled: [1, 5, 0], "
    "the hand PSD")
add("cancelling", [1.0, 0.0, 0.0, 1.0], [1.0, 0.0, 1.0, 0.0], 2.0, 2, 0, [0.25 + 0j, 0j], 2,
    "X = [1, 1], [1, -1]; Y = [1, 1] twice: sum conj X Y = [2, 0]; scale 1/(2 * 2 * 2) = 1/8; bin 1 "
    "is Nyquist, not doubled: [0.25, 0]")


def direct_two(x, y, fs, n, noverlap):
    step = n - noverlap
    count = (len(x) - n) // step + 1
    sxy = [0j] * n
    for s in range(count):
        def spec(v):
            seg = v[s * step : s * step + n]
            return [sum(complex(seg[i]) * cmath.exp(-2j * math.pi * k * i / n) for i in range(n))
                    for k in range(n)]
        fx, fy = spec(x), spec(y)
        for k in range(n):
            sxy[k] += fx[k].conjugate() * fy[k]
    two = [v / (count * fs * n) for v in sxy]
    return [two[(i + (n + 1) // 2) % n] for i in range(n)]


def enc(v):
    if all(isinstance(c, (int, float)) for c in v):
        return v
    v = [complex(c) for c in v]
    return {"re": [c.real for c in v], "im": [c.imag for c in v]}


def add_two(cid, x, y, fs, nperseg, noverlap, csd, segs, why, one_sided=None):
    got = direct_two(x, y, fs, nperseg, noverlap)
    assert all(abs(g - h) < 1e-12 for g, h in zip(got, csd)), (cid, got)
    args = {"x": enc(x), "y": enc(y), "sample_rate": fs, "nperseg": nperseg,
            "noverlap": noverlap, "window": "rectangular"}
    if one_sided is not None:
        args["one_sided"] = one_sided
    cases.append({"id": f"cross_spectral_density.{cid}", "op": "cross_spectral_density",
                  "args": args,
                  "expected": {"frequencies": [(i - nperseg // 2) * fs / nperseg
                                               for i in range(nperseg)],
                               "csd": {"re": [h.real for h in csd], "im": [h.imag for h in csd]},
                               "num_segments": segs},
                  "tol": TOL, "source": why})


add_two("complex_pair", [1, 1j], [1.0, 0.0], 2.0, 2, 0, [0.25 + 0.25j, 0.25 - 0.25j], 1,
        "X = [1 + j, 1 - j], Y = [1, 1]: conj X Y = [1 - j, 1 + j], / (1 * 2 * 2) = [0.25 - 0.25j, "
        "0.25 + 0.25j] in FFT order; shifted (bin 1 = -1 Hz first): [0.25 + 0.25j, 0.25 - 0.25j]")
add_two("mixed", [1.0, 0.0, 0.0, 0.0], [0, 1j, 0, 0], 4.0, 4, 0,
        [-0.0625j, -0.0625 + 0j, 0.0625j, 0.0625 + 0j], 1,
        "real x = delta, complex y = j delta[n-1]: conj X Y = Y = j e^{-j pi k/2} = [j, 1, -j, -1], "
        "/ (1 * 4 * 4) = /16; shifted [bins 2, 3, 0, 1] at -2, -1, 0, 1 Hz: [-j, -1, j, 1]/16")
add_two("real_two_sided", [1.0, 2.0, 0.0, -1.0], [1.0, 2.0, 0.0, -1.0], 1.0, 4, 0,
        [0j, 2.5 + 0j, 1 + 0j, 2.5 + 0j], 1,
        "one_sided false, y = x: |X|^2 = [4, 10, 0, 10], / 4 = [1, 2.5, 0, 2.5]; shifted [0, 2.5, 1, "
        "2.5] at -0.5, -0.25, 0, 0.25 Hz", one_sided=False)
add_two("complex_segments", [1j, 0, 1j, 0], [1.0, 0.0, 0.0, 1.0], 2.0, 2, 0, [0j, -0.25j], 2,
        "X = [j, j] twice; Y = [1, 1], [1, -1]: conj X Y = [-j, -j] + [-j, j] = [-2j, 0], / (2 * 2 * "
        "2) = [-0.25j, 0]; shifted [0, -0.25j]")


def err(cid, x, y, why, **extra):
    args = {"x": x, "y": y, "sample_rate": 1.0}
    args.update(extra)
    cases.append({"id": f"cross_spectral_density.{cid}", "op": "cross_spectral_density",
                  "args": args, "error": "invalid_argument", "source": why})


err("lengths", [1.0, 2.0], [1.0], "x and y differ in length")
err("complex_lengths", {"re": [1.0, 2.0], "im": [0.0, 1.0]}, [1.0], "x and y differ in length")
err("nan", [1.0, "nan"], [1.0, 2.0], "not finite")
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

scaled("fir_impulse_apart", "fir_impulse", -600, 300, {"csd": -300},
       "fir_impulse with x times 2^-600 and y times 2^300: Pxy is proportional to both, so it is "
       "times 2^-300")

# ADR 0899: a sample rate whose 1/(fs sum w^2) leaves the doubles
for _cid, _x, _fs, _f, _e, _why in (
    ("rate_tiny", [2.0**-100, 2.0**-100, 0.0, 0.0], 2.0**-1040, [0.0, 2.0**-1042, 2.0**-1041],
     {"csd": {"re": [2.0**840, 2.0**840, 0.0], "im": [0.0, 0.0, 0.0]}},
     "x = [2^-100, 2^-100, 0, 0], rectangular, one segment: |X|^2 = 2^-200 [4, 2, 0], scale 1/(4 fs) = 2^1038 at fs 2^-1040, bin 1 doubled: [2^840, 2^840, 0]; 1/(4 fs) itself is past the doubles (ADR 0899) with y = x"),
    ("rate_huge", [2.0**500, 2.0**500, 0.0, 0.0], 2.0**1022, [0.0, 2.0**1020, 2.0**1021],
     {"csd": {"re": [2.0**-22, 2.0**-22, 0.0], "im": [0.0, 0.0, 0.0]}},
     "x = [2^500, 2^500, 0, 0], rectangular, one segment: |X|^2 = 2^1000 [4, 2, 0], scale 1/(4 fs) = 2^-1024 at fs 2^1022, bin 1 doubled: [2^-22, 2^-22, 0]; 4 fs itself is past the doubles (ADR 0899) with y = x"),
):
    cases.append({"id": f"cross_spectral_density.{_cid}", "op": "cross_spectral_density",
                  "args": {"x": _x, "y": _x, "sample_rate": _fs, **{"nperseg": 4, "noverlap": 0, "window": "rectangular"}},
                  "expected": {"frequencies": _f, **_e, "num_segments": 1},
                  "tol": TOL, "source": "by hand: " + _why})

doc = {
    "schema": 1,
    "suite": "cross_spectral_density",
    "description": "Cross-spectral density (conventions: Cross-spectral density; ADR 0194).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "cross_spectral_density.json"
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
text = head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n"
if "--check" in sys.argv[1:]:
    if json.loads(out.read_text(encoding="utf-8")) != json.loads(text):
        sys.exit(f"{out} is out of date: run python vectors/generators/cross_spectral_density.py")
    print(f"{out} is up to date")
    sys.exit(0)
out.write_text(text, encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
