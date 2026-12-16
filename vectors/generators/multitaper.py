"""Writes vectors/cases/multitaper.json from the definitions, using only the Python standard library.

It does not import NumPy or SignalForge. The tapers are the eigenvectors of the commuting
tridiagonal matrix of conventions: Spectra (DPSS tapers), found here by cyclic Jacobi rotations on
the whole matrix (not the library's bisection and inverse iteration). Every taper is then checked
against the definition itself: A v = lambda v for the sinc matrix A[n][m] = sin(2 pi W (n - m)) /
(pi (n - m)), to 1e-10, and the tapers are checked orthonormal. Each concentration is v'Av summed
directly. Multitaper PSDs are the DFT of each tapered input summed term by term, averaged, scaled
by 1/(K fs) and folded as Welch, or combined by iterating Thomson's adaptive weights bin by bin
(conventions: Spectra, Multitaper PSD; ADR 0079). The harmonic F-test regresses the same tapered
DFTs on the tapers' sums, bin by bin (conventions: Spectra, Harmonic F-test; ADR 0080).

Run from the repo root: python vectors/generators/multitaper.py [--check]
With --check it writes nothing and exits 1 unless the file matches what it would write (numbers
within 1e-14, since C math libraries can differ in the last bit).
"""

import cmath
import json
import math
import pathlib
import random
import sys

TOL = {"abs": 1e-10, "rel": 1e-10}


def jacobi(a):
    """Eigenvalues and unit eigenvectors (columns) of the symmetric matrix a, by cyclic Jacobi."""
    n = len(a)
    a = [row[:] for row in a]
    v = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    for _ in range(100):
        off = math.fsum(a[i][j] ** 2 for i in range(n) for j in range(n) if i != j)
        if off < 1e-30 * max(1.0, math.fsum(a[i][i] ** 2 for i in range(n))):
            break
        for p in range(n - 1):
            for q in range(p + 1, n):
                if a[p][q] == 0.0:
                    continue
                theta = (a[q][q] - a[p][p]) / (2 * a[p][q])
                t = math.copysign(1.0, theta) / (abs(theta) + math.sqrt(theta * theta + 1))
                c = 1 / math.sqrt(t * t + 1)
                s = t * c
                for k in range(n):
                    akp, akq = a[k][p], a[k][q]
                    a[k][p], a[k][q] = c * akp - s * akq, s * akp + c * akq
                for k in range(n):
                    apk, aqk = a[p][k], a[q][k]
                    a[p][k], a[q][k] = c * apk - s * aqk, s * apk + c * aqk
                for k in range(n):
                    vkp, vkq = v[k][p], v[k][q]
                    v[k][p], v[k][q] = c * vkp - s * vkq, s * vkp + c * vkq
    return [a[i][i] for i in range(n)], [[v[k][i] for k in range(n)] for i in range(n)]


def sinc_matrix(n, w):
    return [[2 * w if i == j else math.sin(2 * math.pi * w * (i - j)) / (math.pi * (i - j))
             for j in range(n)] for i in range(n)]


def dpss(n, nw, k=None):
    w = nw / n
    k = max(1, math.floor(2 * nw) - 1) if k is None else k
    t = [[0.0] * n for _ in range(n)]
    for i in range(n):
        t[i][i] = ((n - 1) / 2 - i) ** 2 * math.cos(2 * math.pi * w)
        if i:
            t[i - 1][i] = t[i][i - 1] = i * (n - i) / 2
    vals, vecs = jacobi(t)
    order = sorted(range(n), key=lambda i: -vals[i])[:k]
    a = sinc_matrix(n, w)
    tapers, conc = [], []
    mid = (n - 1) / 2
    for j, i in enumerate(order):
        v = vecs[i]
        norm = math.sqrt(math.fsum(x * x for x in v))
        v = [x / norm for x in v]
        wt = [1.0 if j % 2 == 0 else mid - m for m in range(n)]
        sign = math.fsum(a * x for a, x in zip(wt, v))
        if abs(sign) <= 1e-12 * math.fsum(abs(a * x) for a, x in zip(wt, v)):
            sign = max(v[: (n + 1) // 2], key=abs)  # the sum is a rounding residue (ADR 0886)
        if sign < 0:
            v = [-x for x in v]
        av = [math.fsum(a[r][m] * v[m] for m in range(n)) for r in range(n)]
        lam = math.fsum(x * y for x, y in zip(v, av))
        assert max(abs(x - lam * y) for x, y in zip(av, v)) < 1e-10, (n, nw, j)
        tapers.append(v)
        conc.append(lam)
    for p in range(k):
        for q in range(k):
            dot = math.fsum(x * y for x, y in zip(tapers[p], tapers[q]))
            assert abs(dot - (p == q)) < 1e-12, (n, nw, p, q)
    assert all(p >= q - 1e-14 for p, q in zip(conc, conc[1:]))
    return tapers, conc


def adaptive(eigen, lam, noise):
    """Thomson's adaptive combination of one bin's eigenspectra (ADR 0079)."""
    s = eigen[0] if len(lam) == 1 else (eigen[0] + eigen[1]) / 2
    if len(lam) == 1 or noise == 0:
        return s
    for _ in range(1000):
        if s <= 0:
            break
        w = [lj / (lj * s + (1 - lj) * noise) ** 2 for lj in lam]
        new = math.fsum(wj * ej for wj, ej in zip(w, eigen)) / math.fsum(w)
        done = abs(new - s) <= 1e-10 * new
        s = new
        if done:
            break
    return s


def multitaper(x, fs, nw, k=None, one_sided=None, nfft=None, adapt=False):
    is_complex = any(isinstance(v, complex) for v in x)
    if one_sided is None:
        one_sided = not is_complex
    n = len(x)
    m = n if nfft is None else nfft
    tapers, lam = dpss(n, nw, k)
    kk = len(tapers)
    eigen = []
    for v in tapers:
        seg = [v[i] * x[i] for i in range(n)]
        eigen.append([abs(sum(seg[i] * cmath.exp(-2j * math.pi * b * i / m) for i in range(n))) ** 2
                      / fs for b in range(m)])
    if adapt:
        noise = math.fsum(abs(v) ** 2 for v in x) / n / fs
        p = [adaptive([e[b] for e in eigen], lam, noise) for b in range(m)]
    else:
        p = [math.fsum(e[b] for e in eigen) / kk for b in range(m)]
    if one_sided:
        h = m // 2 + 1
        last = h - 1 if m % 2 == 0 else h
        psd = [p[b] * (2 if 1 <= b < last else 1) for b in range(h)]
        freqs = [b * fs / m for b in range(h)]
    else:
        psd = [p[(i - m // 2) % m] for i in range(m)]
        freqs = [(i - m // 2) * fs / m for i in range(m)]
    return {"frequencies": freqs, "psd": psd, "sample_rate": fs, "nperseg": n, "num_segments": kk,
            "one_sided": one_sided, "bin_width": fs / m, "enbw_hz": 2 * nw / n * fs, "nfft": m}


def f_test(x, fs, nw, k=None, nfft=None):
    """Thomson's harmonic F-test per bin by direct sums (ADR 0080)."""
    is_complex = any(isinstance(v, complex) for v in x)
    n = len(x)
    m = n if nfft is None else nfft
    tapers, _ = dpss(n, nw, k)
    kk = len(tapers)
    u = [math.fsum(v) for v in tapers]
    uu = math.fsum(a * a for a in u)
    bins = range(m // 2 + 1) if not is_complex else [(i - m // 2) % m for i in range(m)]
    mus, fs_, ps = [], [], []
    for b in bins:
        xs = [sum(v[i] * x[i] * cmath.exp(-2j * math.pi * b * i / m) for i in range(n))
              for v in tapers]
        mu = sum(a * y for a, y in zip(u, xs)) / uu
        resid = math.fsum(abs(y - mu * a) ** 2 for a, y in zip(u, xs))
        num = (kk - 1) * abs(mu) ** 2 * uu
        f = num / resid if resid > 0 else (math.inf if num > 0 else 0.0)
        mus.append(complex(mu))
        fs_.append(f)
        ps.append(0.0 if f == math.inf else (1 + f / (kk - 1)) ** -(kk - 1))
    if is_complex:
        freqs = [(i - m // 2) * fs / m for i in range(m)]
    else:
        freqs = [b * fs / m for b in bins]
    return {"frequencies": freqs, "amplitudes": cplx(mus), "f_statistic": fs_, "p_values": ps,
            "num_tapers": kk}


def removal(x, fs, nw, probability=None, k=None, one_sided=None, nfft=None, adapt=False):
    """Thomson's line removal (ADR 0083): the detection rule of conventions: Multitaper line
    removal on this generator's F-test, each line subtracted sample by sample, then this
    generator's PSD of the residual."""
    is_complex = any(isinstance(v, complex) for v in x)
    n = len(x)
    m = n if nfft is None else nfft
    test = f_test(x, fs, nw, k, nfft)
    alpha = 1 / n if probability is None else probability
    r = math.floor(nw * m / n)
    big_f, ps = test["f_statistic"], test["p_values"]
    mus = [complex(a, b) for a, b in zip(test["amplitudes"]["re"], test["amplitudes"]["im"])]

    def bin_of(j):
        return (j - m // 2) % m if is_complex else j

    def pos(b):
        b %= m
        return (b + m // 2) % m if is_complex else (b if b <= m // 2 else m - b)

    lines = []
    for j in range(len(big_f)):
        if not ps[j] < alpha:
            continue
        others = {pos(bin_of(j) + d) for d in range(-r, r + 1) if d} - {j}
        if all(big_f[j] > big_f[i] if i < j else big_f[j] >= big_f[i] for i in others):
            lines.append(j)
    res = list(x)
    for j in lines:
        b, mu = bin_of(j), mus[j]
        for i in range(n):
            e = cmath.exp(2j * math.pi * ((b * i) % m) / m)
            if is_complex:
                res[i] -= mu * e
            elif b == 0 or 2 * b == m:
                res[i] -= mu.real * e.real
            else:
                res[i] -= 2 * (mu * e).real
    return {"spectrum": multitaper(res, fs, nw, k, one_sided, nfft, adapt),
            "line_frequencies": [test["frequencies"][j] for j in lines],
            "line_amplitudes": cplx([mus[j] for j in lines]),
            "residual": cplx(res) if is_complex else res}


def same(a, b, tol=1e-14):
    if isinstance(a, dict) and isinstance(b, dict):
        return a.keys() == b.keys() and all(same(a[k], b[k], tol) for k in a)
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(same(x, y, tol) for x, y in zip(a, b))
    if isinstance(a, int | float) and isinstance(b, int | float) and not isinstance(a, bool):
        return a == b or abs(a - b) <= tol * max(1.0, abs(b))
    return a == b


def cplx(z):
    return {"re": [v.real for v in z], "im": [v.imag for v in z]}


SRC = ("vectors/generators/multitaper.py (stdlib only): eigenvectors of the commuting tridiagonal "
       "matrix by cyclic Jacobi, each checked against the sinc eigen-equation to 1e-10")
PSRC = SRC + "; each tapered DFT summed term by term, averaged and folded per conventions: Spectra"
FSRC = SRC + ("; each tapered DFT summed term by term, regressed on the tapers' sums per "
               "conventions: Harmonic F-test")
RSRC = SRC + ("; this generator's F-test, the detection rule of conventions: Multitaper line "
               "removal, each line subtracted sample by sample and the residual's PSD by direct sums")
ASRC = PSRC.replace("averaged", "combined by iterating Thomson's adaptive weights per bin (ADR 0079)")


def taper_case(case_id, n, nw, k=None, src=SRC, expected=None):
    args = {"length": n, "half_bandwidth": nw} | ({} if k is None else {"num_tapers": k})
    if expected is None:
        tapers, conc = dpss(n, nw, k)
        expected = {"tapers": tapers, "concentrations": conc}
    return {"id": case_id, "op": "dpss_tapers", "args": args, "expected": expected, "tol": TOL,
            "source": src}


def psd_case(case_id, x, fs, nw, src=PSRC, psd=None, **kw):
    args = {"samples": cplx(x) if any(isinstance(v, complex) for v in x) else x, "sample_rate": fs,
            "half_bandwidth": nw} | kw
    expected = multitaper(x, fs, nw, kw.get("num_tapers"), kw.get("one_sided"), kw.get("nfft"),
                          kw.get("adaptive", False))
    if psd is not None:  # a hand derivation replaces the sums
        assert max(abs(a - b) for a, b in zip(psd, expected["psd"])) < 1e-12
        expected["psd"] = psd
    return {"id": case_id, "op": "multitaper_psd", "args": args, "expected": expected, "tol": TOL,
            "source": src}


def scaled_case(case_id, x, fs, nw, k, r, adaptive=True, **kw):
    """The PSD of ``x`` times 2^k at ``fs`` times 2^r, from the unscaled one: the eigenspectra
    and the noise are all times 2^(2k - r), the adaptive weights see only their ratios, so the
    PSD is times 2^(2k - r), exactly, and the frequencies times 2^r. Past the doubles that is
    +inf."""
    base = psd_case(case_id, x, fs, nw, **({"adaptive": True} if adaptive else {}), **kw)
    big = [v * 2.0**k if isinstance(v, float) else complex(v.real * 2.0**k, v.imag * 2.0**k)
           for v in x]
    base["args"]["samples"] = cplx(big) if any(isinstance(v, complex) for v in x) else big
    base["args"]["sample_rate"] = math.ldexp(fs, r)
    e = base["expected"]
    for name in ("sample_rate", "bin_width", "enbw_hz"):
        e[name] = math.ldexp(e[name], r)
    e["frequencies"] = [math.ldexp(f, r) for f in e["frequencies"]]
    e["psd"] = [ldexp_or_inf(v, 2 * k - r) for v in e["psd"]]
    tol_abs = ldexp_or_inf(TOL["abs"], 2 * k - r)  # the unscaled tolerance, scaled the same way
    base["tol"] = {"abs": 0 if tol_abs == "inf" else tol_abs, "rel": TOL["rel"]}
    why = "homogeneous weights" if adaptive else "each eigenspectrum"
    base["source"] = ((ASRC if adaptive else PSRC) + f"; then the samples times 2^{k} and the "
                      f"sample rate times 2^{r}: the PSD times 2^{2 * k - r} ({why}), the "
                      f"frequencies times 2^{r}")
    return base


def ldexp_or_inf(v, e):
    try:
        return math.ldexp(v, e)
    except OverflowError:
        return "inf"


def f_case(case_id, x, fs, nw, src=FSRC, expected=None, **kw):
    args = {"samples": cplx(x) if any(isinstance(v, complex) for v in x) else x, "sample_rate": fs,
            "half_bandwidth": nw} | kw
    computed = f_test(x, fs, nw, kw.get("num_tapers"), kw.get("nfft"))
    if expected is not None:  # a hand derivation replaces the sums
        assert same(expected, computed, 1e-12), (expected, computed)
        computed = expected
    return {"id": case_id, "op": "harmonic_f_test", "args": args, "expected": computed, "tol": TOL,
            "source": src}


def removal_case(case_id, x, fs, nw, src=RSRC, check=None, **kw):
    args = {"samples": cplx(x) if any(isinstance(v, complex) for v in x) else x, "sample_rate": fs,
            "half_bandwidth": nw} | kw
    computed = removal(x, fs, nw, kw.get("probability"), kw.get("num_tapers"), kw.get("one_sided"),
                       kw.get("nfft"), kw.get("adaptive", False))
    if check is not None:  # a hand derivation the sums must agree with
        check(computed)
    return {"id": case_id, "op": "multitaper_line_removal", "args": args, "expected": computed,
            "tol": TOL, "source": src}


def err(case_id, op, args, why):
    return {"id": case_id, "op": op, "args": args, "error": "invalid_argument", "source": why}


R2 = 1 / math.sqrt(2)
ramp = [float(i % 5) - 2 + 0.25 * math.sin(0.7 * i) for i in range(40)]
tone = [math.sin(2 * math.pi * 0.1013 * i) + 1e-4 * math.cos(2 * math.pi * 0.37 * i)
        for i in range(48)]
chirp = [cmath.exp(1j * (0.3 * i + 0.02 * i * i)) * (1 + 0.05 * i) for i in range(24)]
noise = random.Random(83)
lined = [1.2 * math.cos(2 * math.pi * 10 / 48 * i + 0.4) + 0.3 * math.cos(2 * math.pi * 0.31 * i)
         + 0.2 * noise.gauss(0, 1) for i in range(48)]
cline = [0.8 * cmath.exp(-2j * math.pi * 5 / 32 * i) + 0.15 * complex(noise.gauss(0, 1),
         noise.gauss(0, 1)) for i in range(32)]
twolines = [1.5 * math.cos(2 * math.pi * 0.2 * i) + 0.7 * math.sin(2 * math.pi * 0.42 * i)
            + 0.3 * noise.gauss(0, 1) for i in range(40)]
calm = [0.5 * noise.gauss(0, 1) for _ in range(30)]
pure = [(0.5 + 0.5j) * cmath.exp(2j * math.pi * 3 / 16 * i) for i in range(16)]


def leaves_round_off(freqs, amps):
    def check(c):
        assert same(c["line_frequencies"], freqs, 1e-15), c["line_frequencies"]
        got = [complex(a, b) for a, b in zip(c["line_amplitudes"]["re"],
                                              c["line_amplitudes"]["im"])]
        assert len(got) == len(amps) and all(abs(g - a) < 1e-12 for g, a in zip(got, amps)), got
        res = c["residual"]
        res = res["re"] + res["im"] if isinstance(res, dict) else res
        assert max(abs(v) for v in res) < 1e-12 and max(c["spectrum"]["psd"]) < 1e-24
    return check

cases = [
    taper_case("multitaper.dpss_length_one", 1, 0.3, src="by hand: N = 1 gives the taper [1] and "
               "concentration 2W = 0.6", expected={"tapers": [[1.0]], "concentrations": [0.6]}),
    taper_case("multitaper.dpss_length_two", 2, 0.4, 2,
               src="by hand: N = 2 gives (1, 1)/sqrt 2 and (1, -1)/sqrt 2 (sign rule), with "
               "concentrations 2W +- sin(2 pi W)/pi, W = 0.2",
               expected={"tapers": [[R2, R2], [R2, -R2]],
                         "concentrations": [0.4 + math.sin(0.4 * math.pi) / math.pi,
                                            0.4 - math.sin(0.4 * math.pi) / math.pi]}),
    taper_case("multitaper.dpss_16_nw_2_5_default", 16, 2.5),
    taper_case("multitaper.dpss_64_nw_4_seven", 64, 4.0, 7),
    taper_case("multitaper.dpss_33_odd_three", 33, 3.0, 3),
    taper_case("multitaper.dpss_20_nw_1_5_all", 20, 1.5, 20),
    taper_case("multitaper.dpss_32_nw_2_all", 32, 2.0, 32, src="Jacobi eigenvectors of the "
               "tridiagonal matrix, with the sign rule; the sums of tapers 18 to 31 are below "
               "1e-12 of their scale, so the first half's largest value is positive (ADR 0886)"),
    psd_case("multitaper.real_one_sided", ramp, 1000.0, 3.0),
    psd_case("multitaper.real_two_sided", ramp, 1000.0, 2.5, one_sided=False),
    psd_case("multitaper.real_padded_odd", ramp[:21], 2.0, 2.0, num_tapers=2, nfft=32),
    psd_case("multitaper.complex_two_sided", chirp, 1e6, 3.0),
    psd_case("multitaper.complex_padded", chirp, 1e6, 2.0, num_tapers=4, nfft=31),
    psd_case("multitaper.constant_two", [3.0, 3.0], 2.0, 0.4, num_tapers=2, psd=[4.5, 4.5],
             src="by hand: the two N = 2 tapers put 2c^2 in bin 0 and 2c^2 in bin 1; over K fs "
             "= 4 that is c^2/fs = 4.5 in each, and neither bin is doubled at nfft 2"),
    psd_case("multitaper.adaptive_real_tone", tone, 1.0, 3.0, adaptive=True,
             src=ASRC),
    psd_case("multitaper.adaptive_real_two_sided_padded", ramp, 1000.0, 2.5, adaptive=True,
             one_sided=False, nfft=48, src=ASRC),
    psd_case("multitaper.adaptive_complex", chirp, 1e6, 3.0, num_tapers=5, adaptive=True,
             src=ASRC),
    psd_case("multitaper.adaptive_one_taper", ramp[:21], 2.0, 2.0, num_tapers=1, adaptive=True,
             psd=multitaper(ramp[:21], 2.0, 2.0, 1)["psd"],
             src="by hand: with one taper the adaptive estimate is the plain one (here the plain "
             "estimate from this generator's sums)"),
    psd_case("multitaper.adaptive_equal_eigenspectra", [3.0, 0.0], 2.0, 0.4, num_tapers=2,
             adaptive=True, psd=[2.25, 2.25],
             src="by hand: both N = 2 tapers times (3, 0) are (3/sqrt 2, 0), so both eigenspectra "
             "are 4.5/fs = 2.25 in each bin and any weighted mean of them is 2.25"),
    psd_case("multitaper.adaptive_zeros", [0.0] * 8, 2.0, 2.0, adaptive=True,
             psd=[0.0] * 5, src="by hand: all-zero input gives zeros"),
    scaled_case("multitaper.adaptive_tone_huge", tone, 1.0, 3.0, 300, 0),
    scaled_case("multitaper.adaptive_complex_tiny", chirp, 1e6, 3.0, -300, 0, num_tapers=5),
    scaled_case("multitaper.adaptive_tone_overflow", tone, 1.0, 3.0, 540, 0),
    scaled_case("multitaper.adaptive_rate_tiny", tone, 1.0, 3.0, 0, -600),
    scaled_case("multitaper.tone_tiny_rate_tiny", tone, 1.0, 3.0, -600, -1000, adaptive=False),
    scaled_case("multitaper.complex_huge_rate_huge", chirp, 1e6, 3.0, 600, 1000, adaptive=False,
                num_tapers=5),
    scaled_case("multitaper.adaptive_rate_huge", ramp, 1000.0, 2.5, 0, 600, one_sided=False,
                nfft=48),
    f_case("multitaper.f_test_real_tone", tone, 1.0, 3.0),
    f_case("multitaper.f_test_real_padded", ramp, 1000.0, 2.5, num_tapers=3, nfft=45),
    f_case("multitaper.f_test_complex", chirp, 1e6, 3.0, num_tapers=5),
    f_case("multitaper.f_test_complex_padded_odd", chirp, 1e6, 2.0, nfft=31),
    f_case("multitaper.f_test_length_two", [3.0, 1.0], 1.0, 0.4, num_tapers=2,
           expected={"frequencies": [0.0, 0.5], "amplitudes": {"re": [2.0, 1.0], "im": [0.0, 0.0]},
                     "f_statistic": [4.0, 0.25], "p_values": [0.2, 0.8], "num_tapers": 2},
           src="by hand: with tapers (1, 1)/sqrt 2 and (1, -1)/sqrt 2, U = (sqrt 2, 0); bin 0 has "
           "X = (4, 2)/sqrt 2, so mu = 2, F = 1*4*2/2 = 4; bin 1 has X = (2, 4)/sqrt 2, so mu = 1, "
           "F = 2/8 = 0.25; p = 1/(1 + F)"),
    f_case("multitaper.f_test_zeros", [0.0] * 8, 1.0, 2.0,
           expected={"frequencies": [0.0, 0.125, 0.25, 0.375, 0.5],
                     "amplitudes": {"re": [0.0] * 5, "im": [0.0] * 5},
                     "f_statistic": [0.0] * 5, "p_values": [1.0] * 5, "num_tapers": 3},
           src="by hand: all-zero input has mu = 0 and residual 0, so F = 0 and p = 1"),
    *[{"id": f"multitaper.f_test_length_two_{name}", "op": "harmonic_f_test",
       "args": {"samples": x, "sample_rate": 1.0, "half_bandwidth": 0.4, "num_tapers": 2},
       "expected": {"frequencies": freqs, "amplitudes": amps, "f_statistic": f,
                    "p_values": [1 / (1 + v) for v in f], "num_tapers": 2},
       "tol": TOL, "source": "case f_test_length_two times " + why + " (ADR 0653): F and p do "
       "not depend on the scale, mu scales with the samples"}
      for name, x, freqs, amps, f, why in (
          ("huge", [3 * 2.0**1022, 2.0**1022], [0.0, 0.5],
           {"re": [2.0**1023, 2.0**1022], "im": [0.0, 0.0]}, [4.0, 0.25], "2^1022"),
          ("tiny", [3 * 2.0**-1000, 2.0**-1000], [0.0, 0.5],
           {"re": [2.0**-999, 2.0**-1000], "im": [0.0, 0.0]}, [4.0, 0.25], "2^-1000"),
          ("huge_imaginary", {"re": [0.0, 0.0], "im": [3 * 2.0**1022, 2.0**1022]}, [-0.5, 0.0],
           {"re": [0.0, 0.0], "im": [2.0**1022, 2.0**1023]}, [0.25, 4.0],
           "i 2^1022, two-sided (bin -1/2 first)"))],
    removal_case("multitaper.lines_real", lined, 1.0, 3.0),
    removal_case("multitaper.lines_complex_padded", cline, 1e6, 2.5, num_tapers=4, nfft=40,
                 probability=0.01),
    removal_case("multitaper.lines_real_two_sided_adaptive", twolines, 100.0, 2.5, nfft=50,
                 one_sided=False, adaptive=True),
    removal_case("multitaper.lines_none", calm, 1.0, 2.0, probability=1e-6),
    removal_case("multitaper.lines_pure_complex", pure, 16.0, 2.0,
                 check=leaves_round_off([3.0], [0.5 + 0.5j]),
                 src=RSRC + "; by hand: a bin-centred complex tone c e^{2 pi i 3n/16} has "
                 "X_j = c U_j at bin 3, so mu = c and the residual is 0, and removing it leaves "
                 "round-off"),
    removal_case("multitaper.lines_dc", [2.0] * 12, 1.0, 2.0, check=leaves_round_off([0.0], [2]),
                 src=RSRC + "; by hand: a constant 2 has X_j = 2 U_j at DC, so mu = 2 and "
                 "subtracting Re mu leaves round-off"),
    removal_case("multitaper.lines_nyquist", [1.5 * (-1) ** i for i in range(12)], 1.0, 2.0,
                 check=leaves_round_off([0.5], [1.5]),
                 src=RSRC + "; by hand: 1.5 (-1)^n is the real exponential at bin M/2, so "
                 "mu = 1.5 and subtracting Re mu cos(pi n) leaves round-off"),
    err("multitaper.lines_probability_zero", "multitaper_line_removal",
        {"samples": ramp, "sample_rate": 1.0, "half_bandwidth": 2.0, "probability": 0.0},
        "probability in (0, 1] required"),
    err("multitaper.lines_probability_above_one", "multitaper_line_removal",
        {"samples": ramp, "sample_rate": 1.0, "half_bandwidth": 2.0, "probability": 1.5},
        "probability in (0, 1] required"),
    err("multitaper.lines_probability_nan", "multitaper_line_removal",
        {"samples": ramp, "sample_rate": 1.0, "half_bandwidth": 2.0, "probability": "nan"},
        "probability in (0, 1] required"),
    err("multitaper.lines_one_taper", "multitaper_line_removal",
        {"samples": ramp, "sample_rate": 1.0, "half_bandwidth": 2.0, "num_tapers": 1},
        "the F-test needs at least 2 tapers"),
    err("multitaper.lines_nfft_short", "multitaper_line_removal",
        {"samples": ramp, "sample_rate": 1.0, "half_bandwidth": 2.0, "nfft": 39},
        "nfft >= number of samples required"),
    err("multitaper.f_test_one_taper", "harmonic_f_test",
        {"samples": ramp, "sample_rate": 1.0, "half_bandwidth": 2.0, "num_tapers": 1},
        "the F-test needs at least 2 tapers"),
    err("multitaper.f_test_default_one_taper", "harmonic_f_test",
        {"samples": ramp, "sample_rate": 1.0, "half_bandwidth": 1.0},
        "NW 1 gives one taper by default, too few for the F-test"),
    err("multitaper.f_test_empty", "harmonic_f_test",
        {"samples": [], "sample_rate": 1.0, "half_bandwidth": 1.0}, "at least one sample required"),
    err("multitaper.f_test_nfft_short", "harmonic_f_test",
        {"samples": ramp, "sample_rate": 1.0, "half_bandwidth": 2.0, "nfft": 39},
        "nfft >= number of samples required"),
    err("multitaper.f_test_rate_zero", "harmonic_f_test",
        {"samples": ramp, "sample_rate": 0.0, "half_bandwidth": 2.0},
        "sample_rate must be positive"),
    err("multitaper.dpss_length_zero", "dpss_tapers", {"length": 0, "half_bandwidth": 0.5},
        "length >= 1 required"),
    err("multitaper.dpss_nw_zero", "dpss_tapers", {"length": 8, "half_bandwidth": 0.0},
        "half_bandwidth > 0 required"),
    err("multitaper.dpss_nw_half_length", "dpss_tapers", {"length": 8, "half_bandwidth": 4.0},
        "half_bandwidth < length/2 required"),
    err("multitaper.dpss_nw_nan", "dpss_tapers", {"length": 8, "half_bandwidth": "nan"},
        "half_bandwidth must be finite"),
    err("multitaper.dpss_k_zero", "dpss_tapers", {"length": 8, "half_bandwidth": 2.0,
                                                  "num_tapers": 0}, "num_tapers >= 1 required"),
    err("multitaper.dpss_k_above_length", "dpss_tapers",
        {"length": 8, "half_bandwidth": 2.0, "num_tapers": 9}, "num_tapers <= length required"),
    err("multitaper.psd_empty", "multitaper_psd", {"samples": [], "sample_rate": 1.0,
                                                   "half_bandwidth": 1.0},
        "at least one sample required"),
    err("multitaper.psd_nfft_short", "multitaper_psd",
        {"samples": ramp, "sample_rate": 1.0, "half_bandwidth": 2.0, "nfft": 39},
        "nfft >= number of samples required"),
    err("multitaper.psd_rate_zero", "multitaper_psd",
        {"samples": ramp, "sample_rate": 0.0, "half_bandwidth": 2.0}, "sample_rate must be positive"),
    err("multitaper.psd_nw_too_wide", "multitaper_psd",
        {"samples": ramp[:6], "sample_rate": 1.0, "half_bandwidth": 3.0},
        "half_bandwidth < length/2 required"),
]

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


_rate_scaled("multitaper.real_one_sided", "rate_tiny", -540, -1060)
_rate_scaled("multitaper.real_one_sided", "rate_huge", 500, 1012)

doc = {
    "schema": 1,
    "suite": "multitaper",
    "description": "DPSS tapers, Thomson's multitaper PSD (plain and adaptive), harmonic F-test "
    "and line removal (conventions: Spectra, DPSS tapers, Multitaper PSD, Harmonic F-test, "
    "Multitaper line removal).",
    "cases": cases,
}
out = pathlib.Path(__file__).resolve().parents[1] / "cases" / "multitaper.json"




if "--check" in sys.argv[1:]:
    if not same(json.loads(out.read_text(encoding="utf-8")), json.loads(json.dumps(doc))):
        sys.exit(f"{out} is out of date: run python vectors/generators/multitaper.py")
    print(f"{out} is up to date")
    sys.exit(0)
lines = ",\n".join("    " + json.dumps(c) for c in cases)
head = json.dumps({k: v for k, v in doc.items() if k != "cases"}, indent=2)[:-2]
out.write_text(head + ',\n  "cases": [\n' + lines + "\n  ]\n}\n", encoding="utf-8", newline="\n")
print(f"wrote {out} ({len(cases)} cases)")
