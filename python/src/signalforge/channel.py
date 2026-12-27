"""Channel impairments: AWGN at a given Es/N0, Middleton Class A and colored noise, bit channels
(binary symmetric, erasure, Gilbert-Elliott), frequency offset and drift, phase noise, static,
time-varying and Doppler multipath, fractional and Farrow delay, clock offset, drift and jitter,
Rician block fading and sum-of-sinusoids Doppler fading, I/Q imbalance and DC offset, and
amplifier models (Saleh, Rapp, Ghorbani, memory polynomials).

Definitions are in docs/conventions.md (Channel) and docs/adr/0007-pulse-shaping-channel-evm.md.
"""

from __future__ import annotations

import math
import numbers
import sys

import numpy as np
from numpy.typing import ArrayLike, NDArray

from ._checks import complex_value, count, positive, real, reals, sample_values
from .modulation import _bits


def awgn(
    samples: ArrayLike,
    es_n0_db: float,
    samples_per_symbol: int = 1,
    *,
    seed: int | np.random.Generator,
    signal_power: float | None = None,
) -> NDArray[np.complex128]:
    """Add complex Gaussian noise of variance ``P * sps / 10**(es_n0_db/10)``.

    ``P`` is ``signal_power``, or the measured mean ``|x|^2`` if not given.
    """
    x = np.asarray(samples)
    x = sample_values(x, "samples")
    if x.ndim != 1 or x.size == 0 or not np.iscomplexobj(x):
        raise ValueError("samples must be a non-empty 1-D complex array")
    x = np.asarray(x, dtype=np.complex128)
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    es_n0_db = real(es_n0_db, "es_n0_db")  # a float32 would compute in float32 (ADR 0987)
    sps = count(samples_per_symbol, "samples_per_symbol")
    if sps < 1:
        raise ValueError("samples_per_symbol must be at least 1")
    p = (
        float(np.mean(np.abs(x) ** 2))
        if signal_power is None
        else real(signal_power, "signal_power")
    )
    if not 0 < p < math.inf:
        raise ValueError("signal power must be positive and finite")
    rng = (
        seed
        if isinstance(seed, np.random.Generator)
        else np.random.default_rng(count(seed, "seed"))
    )
    try:
        variance = p * sps * 10 ** (-es_n0_db / 10)
    except OverflowError:
        variance = math.inf
    if not math.isfinite(variance):
        raise ValueError("es_n0_db is so low that the noise variance overflows")
    sigma = math.sqrt(variance / 2)
    noise = rng.standard_normal(x.size) + 1j * rng.standard_normal(x.size)
    return np.asarray(x + sigma * noise, dtype=np.complex128)


def _class_a_terms(
    noise_power: float, impulsive_index: float, gaussian_ratio: float
) -> tuple[list[float], list[float]]:
    """The Class A weights ``e^-A A^m/m!`` and variances ``P ((m/A + G)/(1 + G))``, ``m = 0..M``,
    ``M`` the first ``m > A`` whose weight is under ``1e-20``; each variance positive and finite
    (ADR 0941)."""
    p = real(noise_power, "noise_power")
    if not p > 0:
        raise ValueError("noise_power must be positive")
    a = real(impulsive_index, "impulsive_index")
    if not 0 < a <= 100:
        raise ValueError("impulsive_index must be positive and at most 100")
    g = real(gaussian_ratio, "gaussian_ratio")
    if not g > 0:
        raise ValueError("gaussian_ratio must be positive")
    weights: list[float] = []
    variances: list[float] = []
    w, m = math.exp(-a), 0
    while True:
        weights.append(w)
        # the ratio first, so P near the largest double does not overflow
        s = p * ((m / a + g) / (1 + g))
        if not (math.isfinite(s) and s > 0):
            raise ValueError("a Class A variance is past the doubles")
        variances.append(s)
        if m > a and w < 1e-20:
            return weights, variances
        m += 1
        w = w * a / m


def class_a_pdf(
    values: ArrayLike, noise_power: float, impulsive_index: float, gaussian_ratio: float
) -> NDArray[np.float64]:
    """Middleton Class A density of complex values,
    ``sum_m w_m/(pi s_m) exp(-|z|^2/s_m)``, ``w_m = e^-A A^m/m!``,
    ``s_m = P ((m/A + G)/(1 + G))`` (conventions: Channel, Impulsive noise; ADRs 0934, 0941)."""
    weights, variances = _class_a_terms(noise_power, impulsive_index, gaussian_ratio)
    z = sample_values(np.asarray(values), "values")
    if z.ndim != 1:
        raise ValueError("values must be one-dimensional")
    if not np.all(np.isfinite(z)):
        raise ValueError("values must be finite")
    z = z.astype(np.complex128)
    # an s_m under the normal doubles at P < 1/2: the sum is taken at P 2^-2h, z 2^-h, h the
    # floor of half P's exponent, and each term times 2^-2h, since p(z; P) = 2^-2h p(z 2^-h;
    # P 2^-2h) (ADR 0953); h = 0 elsewhere
    h, lifts = 0, [0] * len(variances)
    if min(variances) < sys.float_info.min and math.frexp(noise_power)[1] // 2 < 0:
        h = math.frexp(noise_power)[1] // 2
        p = math.ldexp(noise_power, -2 * h)
        variances = _class_a_terms(p, impulsive_index, gaussian_ratio)[1]
        # an s_m still under the normal doubles at P 2^-2h (a ratio that small) is P 2^-2h times
        # the ratio at 2^600, the 2^-600 carried into r^2/s_m and ln s_m, its term in logs
        # (ADR 0954)
        ratios = _class_a_terms(1.0, impulsive_index, gaussian_ratio)[1]
        for m, q in enumerate(ratios):
            if variances[m] < sys.float_info.min:
                variances[m], lifts[m] = p * math.ldexp(q, 600), 600
    # |z|^2 is taken at 2^-2k and the 2^2k put back after dividing by s_m: past the doubles, k the
    # larger part's exponent less 500 (ADR 0951); under the normal doubles and not 0, that exponent
    # plus 251, so |z|^2 2^-2k is near 2^-500 and stays in the doubles over any s_m (ADR 0953);
    # k = h elsewhere
    # z 2^-h may go past the doubles (h < 0): r^2 is then past them too, the branch below
    with np.errstate(over="ignore"):
        zr, zi = np.ldexp(z.real, -h), np.ldexp(z.imag, -h)
        r2 = zr * zr + zi * zi
    top = np.frexp(np.maximum(abs(z.real), abs(z.imag)))[1]
    small = (r2 < sys.float_info.min) & (z != 0)
    k = np.where(np.isinf(r2), top - 501, np.where(small, top + 250, h))
    a, b = np.ldexp(z.real, -k), np.ldexp(z.imag, -k)
    r2 = a * a + b * b
    out = np.zeros(z.size)
    # r^2/s_m past the doubles makes its term 0, and a density past them raises below
    with np.errstate(over="ignore"):
        for w, s, lift in zip(weights, variances, lifts, strict=True):
            # pi s_m past the doubles: w_m/pi first (ADR 0951)
            c = w / (math.pi * s) if math.pi * s < math.inf else w / math.pi / s
            t = np.ldexp(r2 / s, 2 * (k - h) + lift)
            e = np.exp(-t)
            # a subnormal s_m (pi s_m keeps only its few bits even where c is finite), or
            # e^(-r^2/s_m) or (with h) the term under the normal doubles: the term in logs, 0
            # where e^(-r^2/s_m) is (ADRs 0950, 0953, 0954, 0962)
            if math.isfinite(c) and lift == 0 and s >= sys.float_info.min:
                term = c * e
                low = (e < sys.float_info.min) | ((h != 0) & (term < sys.float_info.min))
                term = np.ldexp(term, -2 * h)
            else:
                term, low = np.zeros(z.size), np.ones(z.size, dtype=bool)
            ls = math.log(s) + (2 * h - lift) * math.log(2)
            term[low] = np.exp(math.log(w / math.pi) - ls - t[low])
            out += term
    if not np.all(np.isfinite(out)):
        raise ValueError("the Class A density is past the doubles")
    return out


def class_a_noise(
    samples: ArrayLike,
    noise_power: float,
    impulsive_index: float,
    gaussian_ratio: float,
    *,
    seed: int | np.random.Generator,
) -> NDArray[np.complex128]:
    """Add Middleton Class A noise: for each sample, ``m`` drawn by inverting one uniform against
    the cumulative weights of ``class_a_pdf``, then circular complex Gaussian noise of variance
    ``s_m`` (conventions: Channel, Impulsive noise; ADR 0934)."""
    weights, variances = _class_a_terms(noise_power, impulsive_index, gaussian_ratio)
    x = np.asarray(samples)
    x = sample_values(x, "samples")
    if x.ndim != 1:
        raise ValueError("samples must be one-dimensional")
    rng = (
        seed
        if isinstance(seed, np.random.Generator)
        else np.random.default_rng(count(seed, "seed"))
    )
    u = rng.random(x.size)
    m = np.minimum(np.searchsorted(np.cumsum(weights), u, side="right"), len(weights) - 1)
    sigma = np.sqrt(np.asarray(variances)[m] / 2)
    noise = rng.standard_normal(x.size) + 1j * rng.standard_normal(x.size)
    return np.asarray(x + sigma * noise, dtype=np.complex128)


def _probability(value: float, what: str) -> float:
    p = real(value, what)
    if not 0 <= p <= 1:
        raise ValueError(f"{what} must be in [0, 1]")
    return p


def binary_symmetric(
    bits: ArrayLike, error_probability: float, *, seed: int | np.random.Generator
) -> NDArray[np.uint8]:
    """The binary symmetric channel: each bit flips when a uniform draw on ``[0, 1)`` is below
    ``error_probability`` (conventions: Channel, Bit errors; ADR 0935)."""
    b = _bits(bits)
    p = _probability(error_probability, "error_probability")
    rng = (
        seed
        if isinstance(seed, np.random.Generator)
        else np.random.default_rng(count(seed, "seed"))
    )
    return np.asarray(b ^ (rng.random(b.size) < p), dtype=np.uint8)


def binary_erasure(
    bits: ArrayLike, erasure_probability: float, *, seed: int | np.random.Generator
) -> NDArray[np.float64]:
    """The binary erasure channel as LLRs, positive for bit 0 as the demappers give them: each
    bit is erased to 0.0 when a uniform draw on ``[0, 1)`` is below ``erasure_probability`` and
    arrives as ``1 - 2b`` otherwise, ready for :func:`viterbi_decode_soft` (conventions:
    Channel, Bit errors; ADR 0938)."""
    b = _bits(bits)
    p = _probability(erasure_probability, "erasure_probability")
    rng = (
        seed
        if isinstance(seed, np.random.Generator)
        else np.random.default_rng(count(seed, "seed"))
    )
    return np.where(rng.random(b.size) < p, 0.0, 1.0 - 2.0 * b)


def _gilbert_elliott_args(
    p_good_to_bad: float, p_bad_to_good: float, error_good: float, error_bad: float
) -> tuple[float, float, float, float]:
    gb = _probability(p_good_to_bad, "p_good_to_bad")
    bg = _probability(p_bad_to_good, "p_bad_to_good")
    eg = _probability(error_good, "error_good")
    eb = _probability(error_bad, "error_bad")
    if gb + bg == 0:
        raise ValueError("p_good_to_bad + p_bad_to_good must be positive")
    return gb, bg, eg, eb


def gilbert_elliott_error_rate(
    p_good_to_bad: float, p_bad_to_good: float, error_good: float, error_bad: float
) -> float:
    """The Gilbert-Elliott channel's mean error rate,
    ``(p_bg e_g + p_gb e_b)/(p_gb + p_bg)``, taken as ``(p_bg/s) e_g + (p_gb/s) e_b`` with
    ``s = p_gb + p_bg`` (conventions: Channel, Bit errors; ADRs 0935, 0943)."""
    gb, bg, eg, eb = _gilbert_elliott_args(p_good_to_bad, p_bad_to_good, error_good, error_bad)
    s = gb + bg
    return bg / s * eg + gb / s * eb


def gilbert_elliott(
    bits: ArrayLike,
    p_good_to_bad: float,
    p_bad_to_good: float,
    error_good: float,
    error_bad: float,
    *,
    seed: int | np.random.Generator,
) -> NDArray[np.uint8]:
    """The Gilbert-Elliott burst-error channel: a two-state Markov chain, the first state bad
    when a uniform is below ``p_gb/(p_gb + p_bg)``, each bit flipping when a uniform is below
    its state's error probability, then good going bad when a uniform is below ``p_gb`` and bad
    going good when one is below ``p_bg`` (conventions: Channel, Bit errors; ADR 0935)."""
    b = _bits(bits)
    gb, bg, eg, eb = _gilbert_elliott_args(p_good_to_bad, p_bad_to_good, error_good, error_bad)
    rng = (
        seed
        if isinstance(seed, np.random.Generator)
        else np.random.default_rng(count(seed, "seed"))
    )
    if b.size == 0:
        return b.copy()
    bad = bool(rng.random() < gb / (gb + bg))
    draws = rng.random(b.size).tolist()
    moves = rng.random(b.size - 1).tolist()
    flips = np.zeros(b.size, dtype=np.uint8)
    for k, u in enumerate(draws):
        flips[k] = u < (eb if bad else eg)
        if k < len(moves):
            bad = moves[k] >= bg if bad else moves[k] < gb
    return np.asarray(b ^ flips, dtype=np.uint8)


def frequency_offset(
    samples: ArrayLike, offset_hz: float, sample_rate: float, phase: float = 0.0
) -> NDArray[np.complex128]:
    """``x[n] * exp(j*(2*pi*offset_hz*n/sample_rate + phase))``."""
    x = np.asarray(samples)
    x = sample_values(x, "samples")
    if x.ndim != 1:
        raise ValueError("samples must be one-dimensional")
    sample_rate = positive(sample_rate, "sample_rate")
    offset_hz = real(offset_hz, "offset_hz")  # a float32 would compute in float32 (ADR 0987)
    phase = real(phase, "phase")
    # The exact remainder first (ADR 0667): 2 pi offset and offset/fs can overflow, and n/fs does
    # at a subnormal rate.
    nu = math.fmod(offset_hz, sample_rate) / sample_rate
    arg = 2.0 * np.pi * nu * np.arange(x.size) + phase
    return np.asarray(x * np.exp(1j * arg), dtype=np.complex128)


def frequency_drift(
    samples: ArrayLike,
    offset_hz: float,
    rate_hz_per_s: float,
    sample_rate: float,
    phase: float = 0.0,
) -> NDArray[np.complex128]:
    """A frequency that starts at ``offset_hz`` and rises by ``rate_hz_per_s`` each second:
    ``x[n] * exp(j*(2*pi*(nu*n + h*n^2) + phase))``, ``nu = fmod(offset_hz, fs)/fs``,
    ``h = fmod(rate_hz_per_s/fs/fs/2, 1)``, the cycles reduced to the nearest whole one
    (conventions: Channel, Frequency drift; ADR 0930)."""
    x = np.asarray(samples)
    x = sample_values(x, "samples")
    if x.ndim != 1:
        raise ValueError("samples must be one-dimensional")
    sample_rate = positive(sample_rate, "sample_rate")
    offset_hz = real(offset_hz, "offset_hz")  # a float32 would compute in float32 (ADR 0987)
    phase = real(phase, "phase")
    rate_hz_per_s = real(rate_hz_per_s, "rate_hz_per_s")
    half = rate_hz_per_s / sample_rate / sample_rate / 2.0
    if not math.isfinite(half):
        raise ValueError("rate_hz_per_s/sample_rate^2 must be finite")
    nu = math.fmod(offset_hz, sample_rate) / sample_rate
    # n^2 is a whole number, so only the fraction of h counts
    h = math.fmod(half, 1.0)
    n = np.arange(x.size, dtype=np.float64)
    # each product's whole cycles go exactly and its rounding error comes back, so the phase is
    # within about 2^-53 + n^2 2^-105 cycles (ADR 0945)
    n2 = n * n
    p = h * n2
    q = nu * n
    t = (p - np.round(p)) + (q - np.round(q))
    t = t + ((_product_error(h, n2, p) + _product_error(nu, n, q)) + h * _product_error(n, n, n2))
    arg = 2.0 * np.pi * (t - np.round(t)) + phase
    return np.asarray(x * np.exp(1j * arg), dtype=np.complex128)


def _product_error(
    a: float | NDArray[np.float64], b: NDArray[np.float64], p: NDArray[np.float64]
) -> NDArray[np.float64]:
    """``a b - p`` exactly, ``p = a b`` rounded (Dekker's two-product, the same value a fused
    multiply-add gives); the parts must be under about ``2^996`` (ADR 0945)."""

    def split(v: NDArray[np.float64]) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
        c = 134217729.0 * v  # 2^27 + 1
        hi = c - (c - v)
        return hi, v - hi

    ah, al = split(np.asarray(a, dtype=np.float64))
    bh, bl = split(b)
    return np.asarray(((ah * bh - p) + ah * bl + al * bh) + al * bl, dtype=np.float64)


def phase_noise(
    samples: ArrayLike,
    linewidth_hz: float,
    sample_rate: float,
    *,
    seed: int | np.random.Generator,
) -> NDArray[np.complex128]:
    """Wiener phase noise: ``x[n] * exp(j*phi[n])``, ``phi[0] = 0``, Gaussian increments of
    variance ``2*pi*linewidth_hz/sample_rate`` (conventions: Channel, Phase noise)."""
    x = np.asarray(samples)
    x = sample_values(x, "samples")
    if x.ndim != 1:
        raise ValueError("samples must be one-dimensional")
    sample_rate = positive(sample_rate, "sample_rate")
    linewidth_hz = real(linewidth_hz, "linewidth_hz")  # float32 computes in float32 (ADR 0987)
    if not linewidth_hz >= 0:
        raise ValueError("linewidth_hz must be finite and not negative")
    sigma = math.sqrt(2 * math.pi * (linewidth_hz / sample_rate))  # 2 pi linewidth can overflow
    if not math.isfinite(sigma):  # a step past the doubles would make every phase NaN (ADR 0993)
        raise ValueError("linewidth_hz/sample_rate is past the doubles")
    rng = (
        seed
        if isinstance(seed, np.random.Generator)
        else np.random.default_rng(count(seed, "seed"))
    )
    steps = sigma * rng.standard_normal(max(x.size - 1, 0))
    phi = np.concatenate([[0.0], np.cumsum(steps)])[: x.size]
    return np.asarray(x * np.exp(1j * phi), dtype=np.complex128)


def multipath(samples: ArrayLike, delays: ArrayLike, gains: ArrayLike) -> NDArray[np.complex128]:
    """Static tapped delay line: ``y[n] = sum_i gains[i] * x[n - delays[i]]``, as long as the
    input (conventions: Channel, Multipath)."""
    x = np.asarray(samples)
    x = sample_values(x, "samples")
    if x.ndim != 1:
        raise ValueError("samples must be one-dimensional")
    d = np.asarray(delays)
    g = np.asarray(gains)
    if d.ndim != 1 or g.ndim != 1 or d.size != g.size or d.size == 0:
        raise ValueError("delays and gains must be one-dimensional, of equal non-zero length")
    lags = [count(v, "delays") for v in d.tolist()]
    taps = sample_values(g, "gains").astype(np.complex128)
    if not np.all(np.isfinite(taps)):
        raise ValueError("gains must be finite")
    y = np.zeros(x.size, dtype=np.complex128)
    for lag, tap in zip(lags, taps, strict=True):
        if lag < x.size:
            y[lag:] += tap * x[: x.size - lag]
    return y


_FD_BETA = 8.0
_FD_NORM = float(np.i0(_FD_BETA))


def fractional_delay(
    samples: ArrayLike, delay: float, *, half_width: int = 16
) -> NDArray[np.complex128]:
    """Delay by ``delay`` samples through a Kaiser-windowed sinc of ``2*half_width`` taps,
    as long as the input (conventions: Channel, Fractional delay)."""
    x = np.asarray(samples)
    x = sample_values(x, "samples")
    if x.ndim != 1:
        raise ValueError("samples must be one-dimensional")
    d = real(delay, "delay")
    h = count(half_width, "half_width")
    if h < 1:
        raise ValueError("half_width must be at least 1")
    return _read_at(np.asarray(x, dtype=np.complex128), np.arange(x.size, dtype=np.float64) - d, h)


def farrow_delay(
    samples: ArrayLike, delays: ArrayLike, *, order: int = 3
) -> NDArray[np.complex128]:
    """Delay each sample by its own ``delays[n]`` through the order-``order`` Lagrange interpolator
    in Farrow form, as long as the input (conventions: Channel, Farrow variable delay; ADR 0226)."""
    x = np.asarray(samples)
    if x.ndim != 1:
        raise ValueError("samples must be one-dimensional")
    d = np.asarray(delays)
    if d.ndim != 1 or d.size != x.size:
        raise ValueError("delays must be one-dimensional and as long as samples")
    x = sample_values(x, "samples")
    d = reals(d, "delays")
    if not np.all(np.isfinite(d)):
        raise ValueError("delays must be finite")
    n = count(order, "order")
    if n < 1:
        raise ValueError("order must be at least 1")
    return _farrow_read(
        np.asarray(x, dtype=np.complex128), np.arange(x.size, dtype=np.float64) - d, n
    )


def farrow_resample(samples: ArrayLike, ratio: float, *, order: int = 3) -> NDArray[np.complex128]:
    """The input read at ``k / ratio`` for ``k = 0, 1, ...`` through the Farrow interpolator:
    resampling by ``ratio`` = output rate / input rate, with no anti-alias filtering (conventions:
    Channel, Farrow resampler; ADR 0228)."""
    x = np.asarray(samples)
    if x.ndim != 1:
        raise ValueError("samples must be one-dimensional")
    x = sample_values(x, "samples")
    r = real(ratio, "ratio")
    if not (1e-6 <= r <= 1e6):
        raise ValueError("ratio must be finite and within [1e-6, 1e6]")
    n = count(order, "order")
    if n < 1:
        raise ValueError("order must be at least 1")
    if x.size == 0:
        return np.zeros(0, dtype=np.complex128)
    pos = np.arange(int((x.size - 1) * r) + 2, dtype=np.float64) / r
    pos = pos[pos <= x.size - 1]
    return _farrow_read(np.asarray(x, dtype=np.complex128), pos, n)


def _farrow_read(
    xc: NDArray[np.complex128], pos: NDArray[np.float64], n: int
) -> NDArray[np.complex128]:
    """The order-``n`` Lagrange interpolator in Farrow form read at each position, ``xc`` zero
    outside (conventions: Channel, Farrow variable delay)."""
    half = (n - 1) / 2
    c = np.zeros((n + 1, n + 1))
    for j in range(n + 1):
        poly = [1.0]
        for m in range(n + 1):
            if m == j:
                continue
            s = half - m
            g = float(j - m)
            nxt = [0.0] * (len(poly) + 1)
            for k, pk in enumerate(poly):
                nxt[k] += pk * s / g
                nxt[k + 1] += pk / g
            poly = nxt
        c[j] = poly
    q = pos - half
    b = np.floor(q)
    mu = q - b
    v = np.zeros((n + 1, pos.size), dtype=np.complex128)
    for j in range(n + 1):
        idx = b + j
        valid = (idx >= 0) & (idx < xc.size)
        xj = np.zeros(pos.size, dtype=np.complex128)
        xj[valid] = xc[idx[valid].astype(np.int64)]
        for k in range(n + 1):
            v[k] += c[j, k] * xj
    y = v[n].copy()
    for k in range(n - 1, -1, -1):
        y = y * mu + v[k]
    return np.asarray(y, dtype=np.complex128)


def _read_at(x: NDArray[np.complex128], pos: NDArray[np.float64], h: int) -> NDArray[np.complex128]:
    """``z(t)`` at each position through the fractional-delay kernel, the taps summed in order."""
    n = x.size
    y = np.zeros(pos.size, dtype=np.complex128)
    base = np.floor(pos)
    # the kernel depends on the sample only through its fraction, which takes few distinct
    # values: evaluate it once per fraction (the same arithmetic) and gather
    frac, which = np.unique(pos - base, return_inverse=True)
    on_grid = frac == 0
    norm = _FD_NORM
    for j in range(-h + 1, h + 1):
        t = frac - j
        with np.errstate(invalid="ignore", divide="ignore"):
            s = np.where(t == 0, 1.0, np.sin(math.pi * t) / (math.pi * t))
        s = np.where(on_grid & (t != 0), 0.0, s)
        w = np.i0(_FD_BETA * np.sqrt(np.maximum(1 - (t / h) ** 2, 0.0))) / norm
        tap = np.where(np.abs(t) < h, s * w, 0.0)[which]
        m = base + j
        valid = (m >= 0) & (m < n)
        if valid.any():
            y[valid] += tap[valid] * x[m[valid].astype(np.int64)]
    return y


def clock_offset(samples: ArrayLike, ppm: float, *, half_width: int = 16) -> NDArray[np.complex128]:
    """The input read every ``1 + ppm/1e6`` samples through the fractional-delay kernel: a
    receiver whose sample clock is off by ``ppm`` (conventions: Channel, Sample clock offset)."""
    x = np.asarray(samples)
    x = sample_values(x, "samples")
    if x.ndim != 1:
        raise ValueError("samples must be one-dimensional")
    e = real(ppm, "ppm")
    if abs(e) > 1e5:
        raise ValueError("ppm must be within 1e5")
    h = count(half_width, "half_width")
    if h < 1:
        raise ValueError("half_width must be at least 1")
    r = 1 + e / 1e6
    pos = np.arange(int((x.size - 1) / r) + 2, dtype=np.float64) * r if x.size else np.zeros(0)
    pos = pos[pos <= x.size - 1]
    return _read_at(np.asarray(x, dtype=np.complex128), pos, h)


def clock_drift(
    samples: ArrayLike, ppm_start: float, ppm_end: float, *, half_width: int = 16
) -> NDArray[np.complex128]:
    """The input read by a receiver whose clock offset moves linearly from ``ppm_start`` at the
    first input sample to ``ppm_end`` at the last (conventions: Channel, Sample clock drift)."""
    x = np.asarray(samples)
    x = sample_values(x, "samples")
    if x.ndim != 1:
        raise ValueError("samples must be one-dimensional")
    p0 = real(ppm_start, "ppm_start")  # each in full, as in C# (ADR 0990)
    if abs(p0) > 1e5:
        raise ValueError("ppm_start must be within 1e5")
    p1 = real(ppm_end, "ppm_end")
    if abs(p1) > 1e5:
        raise ValueError("ppm_end must be within 1e5")
    h = count(half_width, "half_width")
    if h < 1:
        raise ValueError("half_width must be at least 1")
    if x.size == 0:
        return np.zeros(0, dtype=np.complex128)
    r = 1 + p0 / 1e6
    d = (p1 - p0) / 1e6 / (x.size - 1) if x.size > 1 else 0.0
    # every step is at least 0.9, so this many positions reach past the end
    n = np.arange(int((x.size - 1) / 0.9) + 2, dtype=np.float64)
    pos = n * r if d == 0 else r * np.expm1(n * math.log1p(d)) / d
    past = np.flatnonzero(pos > x.size - 1)
    return _read_at(np.asarray(x, dtype=np.complex128), pos[: past[0]], h)


def clock_jitter(
    samples: ArrayLike,
    rms: float,
    *,
    seed: int | np.random.Generator,
    half_width: int = 16,
) -> NDArray[np.complex128]:
    """The input read at ``n + rms*g[n]``, ``g`` independent standard Gaussians, through the
    fractional-delay kernel: white sampling jitter of ``rms`` samples (conventions: Channel,
    Sample clock jitter)."""
    x = np.asarray(samples)
    x = sample_values(x, "samples")
    if x.ndim != 1:
        raise ValueError("samples must be one-dimensional")
    sigma = real(rms, "rms")
    if not 0 <= sigma <= 0.5:
        raise ValueError("rms must be between 0 and 0.5 samples")
    h = count(half_width, "half_width")
    if h < 1:
        raise ValueError("half_width must be at least 1")
    rng = (
        seed
        if isinstance(seed, np.random.Generator)
        else np.random.default_rng(count(seed, "seed"))
    )
    pos = np.arange(x.size, dtype=np.float64) + sigma * rng.standard_normal(x.size)
    return _read_at(np.asarray(x, dtype=np.complex128), pos, h)


def _k_factor(k_factor: float) -> float:
    """The Rician K-factor as a float, at least 0, ``inf`` allowed; an int past the doubles is
    refused, as ``real_values`` refuses one (ADR 0944)."""
    if isinstance(k_factor, bool | np.bool_) or not isinstance(k_factor, numbers.Real):
        raise ValueError("k_factor must be a number")
    try:
        k = float(k_factor)
    except OverflowError:  # an int too large for a float
        raise ValueError("k_factor must fit in a double") from None
    if not k >= 0:
        raise ValueError("k_factor must not be negative or NaN")
    return k


def rician_fading(
    samples: ArrayLike,
    k_factor: float,
    block_length: int,
    *,
    seed: int | np.random.Generator,
) -> NDArray[np.complex128]:
    """Flat block fading: each block of ``block_length`` samples times one Rician gain of unit
    mean power, ``k_factor = 0`` for Rayleigh (conventions: Channel, Block fading)."""
    x = np.asarray(samples)
    x = sample_values(x, "samples")
    if x.ndim != 1:
        raise ValueError("samples must be one-dimensional")
    k = _k_factor(k_factor)
    length = count(block_length, "block_length")
    if length < 1:
        raise ValueError("block_length must be at least 1")
    rng = (
        seed
        if isinstance(seed, np.random.Generator)
        else np.random.default_rng(count(seed, "seed"))
    )
    if math.isinf(k):
        return np.asarray(x, dtype=np.complex128).copy()
    blocks = -(-x.size // length)
    ab = rng.standard_normal((blocks, 2))
    scatter = (ab[:, 0] + 1j * ab[:, 1]) / math.sqrt(2)
    g = math.sqrt(k / (k + 1)) + math.sqrt(1 / (k + 1)) * scatter
    return np.asarray(x * np.repeat(g, length)[: x.size], dtype=np.complex128)


def sinusoid_fading(
    samples: ArrayLike,
    doppler_hz: float,
    sample_rate: float,
    angles: ArrayLike,
    phases: ArrayLike,
) -> NDArray[np.complex128]:
    """Flat fading from a sum of sinusoids: ``x[n] * g[n]``,
    ``g[n] = M^(-1/2) sum_m exp(j*(2*pi*nu*cos(a_m)*n + p_m))``, ``nu = doppler_hz/sample_rate``,
    the cycles reduced to the nearest whole one (conventions: Channel, Doppler fading; ADR
    0931)."""
    x = np.asarray(samples)
    x = sample_values(x, "samples")
    if x.ndim != 1:
        raise ValueError("samples must be one-dimensional")
    a, p = reals(angles, "angles"), reals(phases, "phases")
    if a.ndim != 1 or p.ndim != 1:
        raise ValueError("angles and phases must be one-dimensional")
    if a.size < 1:
        raise ValueError("angles needs at least 1")
    if a.size != p.size:
        raise ValueError("angles and phases must be the same length")
    if not (np.all(np.isfinite(a)) and np.all(np.isfinite(p))):
        raise ValueError("angles and phases must be finite")
    fs, fd = real(sample_rate, "sample_rate"), real(doppler_hz, "doppler_hz")
    if not 0 < fs < math.inf:
        raise ValueError("sample_rate must be positive and finite")
    if not 0 <= fd < math.inf:
        raise ValueError("doppler_hz must be finite and not negative")
    nu = fd / fs
    if not math.isfinite(nu):
        raise ValueError("doppler_hz/sample_rate must be finite")
    f = nu * np.cos(a)
    g = np.zeros(x.size, dtype=np.complex128)
    n = np.arange(x.size, dtype=np.float64)
    for fm, pm in zip(f.tolist(), p.tolist(), strict=True):
        c = fm * n
        g += np.exp(1j * (2.0 * np.pi * (c - np.round(c)) + pm))
    return np.asarray(x * ((1.0 / math.sqrt(a.size)) * g), dtype=np.complex128)


def doppler_fading(
    samples: ArrayLike,
    doppler_hz: float,
    sample_rate: float,
    *,
    seed: int | np.random.Generator,
    num_sinusoids: int = 16,
) -> NDArray[np.complex128]:
    """Rayleigh fading with the Clarke spectrum: ``sinusoid_fading`` with ``M = num_sinusoids``
    angles ``(2*pi*m + theta)/M``, ``m = 1..M``, and phases, ``theta`` and then the phases drawn
    uniform on ``[-pi, pi)``; the gain's autocorrelation is ``J0(2*pi*doppler_hz*k/sample_rate)``
    (conventions: Channel, Doppler fading; ADR 0931)."""
    m = _num_sinusoids(num_sinusoids)
    rng = (
        seed
        if isinstance(seed, np.random.Generator)
        else np.random.default_rng(count(seed, "seed"))
    )
    theta = rng.uniform(-math.pi, math.pi)
    phases = rng.uniform(-math.pi, math.pi, m)
    angles = (2 * math.pi * np.arange(1, m + 1) + theta) / m
    return sinusoid_fading(samples, doppler_hz, sample_rate, angles, phases)


MAX_SINUSOIDS = 2**20


def _num_sinusoids(v: int) -> int:
    """``num_sinusoids`` from 1 to ``2^20``: a Clarke model takes tens, and the cap keeps a slip
    such as ``10**9`` from allocating gigabytes (ADR 0947)."""
    m = count(v, "num_sinusoids")
    if not 1 <= m <= MAX_SINUSOIDS:
        raise ValueError("num_sinusoids must be from 1 to 2**20")
    return m


def rician_doppler_fading(
    samples: ArrayLike,
    doppler_hz: float,
    sample_rate: float,
    k_factor: float,
    *,
    seed: int | np.random.Generator,
    los_angle: float = 0.0,
    num_sinusoids: int = 16,
) -> NDArray[np.complex128]:
    """Rician fading with the Clarke spectrum: ``sqrt(K/(K+1))`` times the line of sight, one
    sinusoid at ``los_angle`` and phase 0, plus ``sqrt(1/(K+1))`` times ``doppler_fading``;
    ``k_factor = inf`` is the line of sight alone and draws nothing (conventions: Channel,
    Doppler fading; ADR 0932)."""
    k = _k_factor(k_factor)
    a0 = real(los_angle, "los_angle")
    m = _num_sinusoids(num_sinusoids)
    rng = (
        seed
        if isinstance(seed, np.random.Generator)
        else np.random.default_rng(count(seed, "seed"))
    )
    los = sinusoid_fading(samples, doppler_hz, sample_rate, [a0], [0.0])
    if math.isinf(k):
        return los
    scatter = doppler_fading(samples, doppler_hz, sample_rate, seed=rng, num_sinusoids=m)
    return np.asarray(
        math.sqrt(k / (k + 1)) * los + math.sqrt(1 / (k + 1)) * scatter, dtype=np.complex128
    )


def time_varying_multipath(
    samples: ArrayLike, delays: ArrayLike, gains: ArrayLike
) -> NDArray[np.complex128]:
    """Time-varying tapped delay line: ``y[n] = sum_i gains[i][n] * x[n - delays[i]]``, one row
    of gains per path, each as long as the samples, the gain taken at the output sample
    (conventions: Channel, Multipath; ADR 0933)."""
    x = np.asarray(samples)
    x = sample_values(x, "samples")
    if x.ndim != 1:
        raise ValueError("samples must be one-dimensional")
    lags = _path_delays(delays)
    g = sample_values(np.asarray(gains), "gains").astype(np.complex128)
    if g.shape != (len(lags), x.size):
        raise ValueError("gains must have one row per delay, each as long as samples")
    if not np.all(np.isfinite(g)):
        raise ValueError("gains must be finite")
    y = np.zeros(x.size, dtype=np.complex128)
    for lag, row in zip(lags, g, strict=True):
        if lag < x.size:
            y[lag:] += row[lag:] * x[: x.size - lag]
    return y


def _path_delays(delays: ArrayLike) -> list[int]:
    d = np.asarray(delays)
    if d.ndim != 1 or d.size == 0:
        raise ValueError("delays must be one-dimensional with at least one path")
    return [count(v, "delays") for v in d.tolist()]


def doppler_multipath(
    samples: ArrayLike,
    delays: ArrayLike,
    powers: ArrayLike,
    doppler_hz: float,
    sample_rate: float,
    *,
    seed: int | np.random.Generator,
    num_sinusoids: int = 16,
) -> NDArray[np.complex128]:
    """Frequency-selective fading: ``time_varying_multipath`` with path ``i``'s gains
    ``sqrt(powers[i])`` times a ``doppler_fading`` gain, drawn path by path in order
    (conventions: Channel, Multipath; ADR 0933)."""
    x = np.asarray(samples)
    x = sample_values(x, "samples")
    if x.ndim != 1:
        raise ValueError("samples must be one-dimensional")
    lags = _path_delays(delays)
    p = reals(powers, "powers")
    if p.ndim != 1 or p.size != len(lags):
        raise ValueError("powers must be one-dimensional, one per delay")
    if not np.all((p >= 0) & np.isfinite(p)):
        raise ValueError("powers must be finite and not negative")
    _num_sinusoids(num_sinusoids)  # before the row of ones (ADR 0947)
    rng = (
        seed
        if isinstance(seed, np.random.Generator)
        else np.random.default_rng(count(seed, "seed"))
    )
    ones = np.ones(x.size)
    rows = [
        math.sqrt(pi)
        * doppler_fading(ones, doppler_hz, sample_rate, seed=rng, num_sinusoids=num_sinusoids)
        for pi in p.tolist()
    ]
    return time_varying_multipath(x, lags, np.array(rows).reshape(len(lags), x.size))


def _interpolate(y: list[complex], t: float, half_width: int) -> complex:
    """``z(t)`` through the fractional-delay kernel (conventions: Synchronization, Tracking
    loops); the same arithmetic as ``fractional_delay``."""
    h = half_width
    b = math.floor(t)
    f = t - b
    tt = f - np.arange(-h + 1, h + 1)
    with np.errstate(invalid="ignore", divide="ignore"):
        s = np.where(tt == 0, 1.0, np.sin(math.pi * tt) / (math.pi * tt))
    if f == 0:
        s = np.where(tt != 0, 0.0, s)
    w = np.i0(_FD_BETA * np.sqrt(np.maximum(1 - (tt / h) ** 2, 0.0))) / _FD_NORM
    taps = np.where(np.abs(tt) < h, s * w, 0.0).tolist()
    acc = 0j
    for i in range(max(0, h - 1 - b), min(2 * h, len(y) + h - 1 - b)):
        acc += taps[i] * y[b - h + 1 + i]
    return acc


def _imbalance_gain(gain_db: float, phase: float) -> float:
    gain_db = real(gain_db, "gain_db")  # a float32 would compute in float32 (ADR 0987)
    phase = real(phase, "phase")
    try:
        g = float(10.0 ** (gain_db / 20.0))
    except OverflowError:
        g = math.inf
    if not 0 < g < math.inf:
        raise ValueError("gain_db is out of range")
    return g


def iq_imbalance(samples: ArrayLike, gain_db: float, phase: float) -> NDArray[np.complex128]:
    """``I + j*g*(Q*cos(phase) + I*sin(phase))``, ``g = 10**(gain_db/20)``: the error on the Q
    branch (conventions: Channel, IQ imbalance)."""
    x = np.asarray(samples)
    if x.ndim != 1:
        raise ValueError("samples must be one-dimensional")
    g = _imbalance_gain(gain_db, phase)
    x = sample_values(x, "samples")
    i, q = x.real.astype(np.float64), x.imag.astype(np.float64)
    y = np.empty(i.shape, np.complex128)  # set by parts: 1j * inf would make the real part NaN
    y.real = i
    with np.errstate(over="ignore"):  # a Q branch past the largest double is ±inf, as in IEEE
        y.imag = q * (g * math.cos(phase)) + i * (g * math.sin(phase))
    return y


def iq_image_rejection_db(gain_db: float, phase: float) -> float:
    """Tone-to-image power ratio in dB of ``iq_imbalance(gain_db, phase)``; ``inf`` with no
    imbalance (conventions: Channel, Image rejection)."""
    _imbalance_gain(gain_db, phase)
    # (1 + g^2 ± 2g cos) as (1 - h)^2 + 4h cos^2 or sin^2 of phase/2, h = min(g, 1/g): the ratio is
    # the same for g and 1/g, and neither cancels nor overflows (ADR 0991)
    h = 10.0 ** (-abs(float(gain_db)) / 20.0)
    a, t, half = 1.0 - h, 2.0 * math.sqrt(h), float(phase) / 2.0
    num = _norm(a, t * math.cos(half))
    # t*sin(phase/2) is sqrt(h)*phase where phase/2 can round or reach 0 (ADR 1009)
    den = _norm(a, math.sqrt(h) * float(phase) if abs(phase) < 1e-300 else t * math.sin(half))
    if den == 0:
        return math.inf
    # near 0 dB from the exact difference num^2 - den^2 = 4h cos(phase), which 1 - h can round away
    x = 4.0 * h * math.cos(float(phase)) / den / den
    if abs(x) < 0.5:
        return 10.0 * math.log1p(x) / math.log(10.0)
    # num > 0: a = 0 only at h = 1, and cos(phase/2) is never 0 at a double
    return 20.0 * (math.log10(num) - math.log10(den))


def _norm(u: float, v: float) -> float:
    """``sqrt(u^2 + v^2)``, scaled by the larger so that neither square underflows (ADR 0991)."""
    m = max(abs(u), abs(v))
    if m == 0:
        return 0.0
    p, q = u / m, v / m
    return m * math.sqrt(p * p + q * q)


def _unit(x: NDArray[np.complex128], r: NDArray[np.float64]) -> NDArray[np.complex128]:
    """``x/r`` by parts: NumPy's complex quotient takes ``1/r``, past the doubles for a subnormal
    ``r`` (ADR 0888)."""
    return np.asarray(x.real / r + 1j * (x.imag / r), dtype=np.complex128)


def _envelope(samples: ArrayLike) -> NDArray[np.complex128]:
    x = np.asarray(samples)
    x = sample_values(x, "samples")
    if x.ndim != 1:
        raise ValueError("samples must be one-dimensional")
    return np.asarray(x, dtype=np.complex128)


def saleh_amplifier(
    samples: ArrayLike, alpha_a: float, beta_a: float, alpha_phi: float, beta_phi: float
) -> NDArray[np.complex128]:
    """Saleh's travelling-wave tube model ``A(r) = aa r/(1 + ba r^2)``,
    ``Phi(r) = ap r^2/(1 + bp r^2)`` (conventions: Channel, Amplifier models; ADR 0114)."""
    x = _envelope(samples)
    # each parameter in full, in the order of the parameters, as in C# (ADR 0989)
    aa = real(alpha_a, "alpha_a")
    if aa <= 0:
        raise ValueError("alpha_a must be positive")
    ba = real(beta_a, "beta_a")
    if ba < 0:
        raise ValueError("beta_a must not be negative")
    ap = real(alpha_phi, "alpha_phi")
    bp = real(beta_phi, "beta_phi")
    if bp < 0:
        raise ValueError("beta_phi must not be negative")
    r = np.abs(x)
    with np.errstate(over="ignore", invalid="ignore"):
        # (b r) r, not b r^2: a square past the doubles overflows only with its product (ADR 0992)
        d = 1 + (ba * r) * r if ba > 0 else np.ones(r.shape)
        num = (ap * r) * r
        e = 1 + (bp * r) * r
        y = x * (aa / d)
        phi = num / e
    # a non-finite sample comes out NaN here too: its unit phasor or its phase is NaN
    far_a = ~np.isfinite(d)
    far_p = ~(np.isfinite(num) & np.isfinite(e))
    far = far_a | far_p
    if far.any():
        # past the doubles A(r) = aa/(ba r) and Phi(r) = ap/(r^-2 + bp), from h = |x|/2, which
        # is finite where |x| need not be
        xr, xi = x.real[far] * 0.5, x.imag[far] * 0.5
        h = np.abs(xr + 1j * xi)
        s = 0.5 / h
        a, p = far_a[far], far_p[far]
        if a.any():
            q = aa / ba
            amp = (q / h[a] if math.isfinite(q) else aa / h[a] / ba) * 0.5
            y[far_a] = (xr[a] / h[a] + 1j * (xi[a] / h[a])) * amp
        if p.any():
            phi[far_p] = ap / (s[p] * s[p] + bp) if ap != 0 else ap
    return np.asarray(y * np.exp(1j * phi))


def rapp_amplifier(
    samples: ArrayLike, gain: float, saturation: float, smoothness: float
) -> NDArray[np.complex128]:
    """Rapp's solid-state model ``A(r) = g r/(1 + (g r/A_sat)^(2p))^(1/(2p))``, no phase shift
    (conventions: Channel, Amplifier models; ADR 0114)."""
    x = _envelope(samples)
    # each parameter in full, in the order of the parameters, as in C# (ADR 0989)
    g = real(gain, "gain")
    if g <= 0:
        raise ValueError("gain must be positive")
    a_sat = real(saturation, "saturation")
    if a_sat <= 0:
        raise ValueError("saturation must be positive")
    p = real(smoothness, "smoothness")
    if p <= 0:
        raise ValueError("smoothness must be positive")
    r = np.abs(x)
    u = g * r / a_sat
    y = np.empty_like(x)
    lo = u <= 1
    hi = ~lo
    y[lo] = x[lo] * (g / (1 + u[lo] ** (2 * p)) ** (1 / (2 * p)))
    y[hi] = _unit(x[hi], r[hi]) * (a_sat / (1 + u[hi] ** (-2 * p)) ** (1 / (2 * p)))
    return y


def modified_rapp_amplifier(
    samples: ArrayLike,
    gain: float,
    saturation: float,
    smoothness: float,
    phase_scale: float,
    phase_saturation: float,
    phase_power: float,
) -> NDArray[np.complex128]:
    """Rapp's model with AM/PM ``Phi(r) = a r^q/(1 + (r/b)^q)`` radians, ``a`` the phase scale,
    ``b`` the phase saturation and ``q`` the phase power (conventions: Channel, Amplifier models;
    ADR 0795)."""
    a = real(phase_scale, "phase_scale")
    b = real(phase_saturation, "phase_saturation")
    if b <= 0:  # each checked in turn, as in C#
        raise ValueError("phase_saturation must be positive")
    q = real(phase_power, "phase_power")
    if q <= 0:
        raise ValueError("phase_power must be positive")
    y = rapp_amplifier(samples, gain, saturation, smoothness)
    if a == 0:  # no AM/PM: Rapp exactly, even where r^q or b^q is past the doubles
        return y
    r = np.abs(_envelope(samples))
    v = r / b
    phi = np.empty_like(r)
    lo = v <= 1
    hi = ~lo
    with np.errstate(over="ignore", invalid="ignore"):  # a phase past the doubles is not finite
        phi[lo] = a * r[lo] ** q / (1 + v[lo] ** q)
        phi[hi] = a * np.float64(b) ** q / (1 + v[hi] ** -q)
        big = ~np.isfinite(phi)
        if big.any():  # r^q or b^q past the doubles: its quarter powers into a in turn
            low = v[big] <= 1
            p = np.where(low, r[big], b) ** (q / 4)
            d = 1 + v[big] ** np.where(low, q, -q)
            phi[big] = a * p * p * p * p / d
        return np.asarray(y * np.exp(1j * phi))


def _saturating(
    r: NDArray[np.float64], scale: float, power: float, knee: float
) -> NDArray[np.float64]:
    """``scale·r^power/(1 + knee·r^power)``, as ``scale/(r^-power + knee)`` above ``r = 1`` so a
    large drive reads the limit ``scale/knee`` instead of inf/inf."""
    out = np.empty_like(r)
    lo = r <= 1
    hi = ~lo
    t = r[lo] ** power
    out[lo] = scale * t / (1 + knee * t)
    out[hi] = scale / (r[hi] ** -power + knee)
    return out


def _ghorbani_term(value: float, what: str) -> float:
    """One Ghorbani parameter: ``x1``, ``x2`` and ``y2`` positive, ``x3`` and ``y3`` not negative,
    ``x4``, ``y1`` and ``y4`` any finite number."""
    v = real(value, what)
    if what in ("x1", "x2", "y2") and v <= 0:
        raise ValueError(f"{what} must be positive")
    if what in ("x3", "y3") and v < 0:
        raise ValueError(f"{what} must not be negative")
    return v


def ghorbani_amplifier(
    samples: ArrayLike,
    x1: float,
    x2: float,
    x3: float,
    x4: float,
    y1: float,
    y2: float,
    y3: float,
    y4: float,
) -> NDArray[np.complex128]:
    """Ghorbani's solid-state model ``A(r) = x1 r^x2/(1 + x3 r^x2) + x4 r``,
    ``Phi(r) = y1 r^y2/(1 + y3 r^y2) + y4 r`` (conventions: Channel, Amplifier models;
    ADR 0646)."""
    x = _envelope(samples)
    # each parameter in full, in the order of the parameters, as in C# (ADR 0989)
    a1, a2, a3, a4, p1, p2, p3, p4 = (
        _ghorbani_term(v, k)
        for v, k in (
            (x1, "x1"),
            (x2, "x2"),
            (x3, "x3"),
            (x4, "x4"),
            (y1, "y1"),
            (y2, "y2"),
            (y3, "y3"),
            (y4, "y4"),
        )
    )
    r = np.abs(x)
    y = np.zeros_like(x)
    on = r != 0  # not r > 0: a NaN sample must come out NaN, not 0
    ro = r[on]
    # an amplitude past the doubles is not finite, as documented, so no warning for it
    with np.errstate(divide="ignore", over="ignore", invalid="ignore"):
        amp = _saturating(ro, a1, a2, a3) + a4 * ro
        phi = _saturating(ro, p1, p2, p3) + p4 * ro
        y[on] = _unit(x[on], ro) * amp * np.exp(1j * phi)
    return y


def memory_polynomial(samples: ArrayLike, coefficients: ArrayLike) -> NDArray[np.complex128]:
    """Kim and Konstantinou's memory polynomial ``y[n] = sum_q sum_k a[k][q] x[n-q] |x[n-q]|^k``,
    row ``k`` the order ``k + 1``, column ``q`` the delay, ``x`` 0 before the record
    (conventions: Channel, Amplifier models; ADR 0647)."""
    x = _envelope(samples)
    return _memory_sum(x, _coefficient_table(coefficients, "coefficients", 2))


def _exponent(v: NDArray[np.complex128]) -> int:
    """The exponent e of the largest real or imaginary part, 2^e <= it < 2^(e + 1); 0 for none."""
    top = float(np.max(np.maximum(np.abs(v.real), np.abs(v.imag)), initial=0.0))
    return math.frexp(top)[1] - 1 if top > 0 else 0


def memory_polynomial_fit(
    samples: ArrayLike, output: ArrayLike, orders: int, delays: int
) -> NDArray[np.complex128]:
    """The ``orders`` by ``delays`` memory polynomial table that best fits ``output`` to
    ``samples`` in least squares over every sample, by Householder QR (conventions: Channel,
    Amplifier models, Memory polynomial fit; ADR 0797)."""
    x = _envelope(samples)
    try:
        y = np.asarray(sample_values(np.asarray(output), "output"), dtype=np.complex128)
    except (TypeError, ValueError):
        raise ValueError("output must be numbers") from None
    if y.ndim != 1:
        raise ValueError("output must be one-dimensional")
    if y.size != x.size:
        raise ValueError("output must have the same length as samples")
    k = count(orders, "orders")  # each in full, as in C# (ADR 0990)
    if k < 1:
        raise ValueError("orders must be at least 1")
    d = count(delays, "delays")
    if d < 1:
        raise ValueError("delays must be at least 1")
    if k * d > x.size:
        raise ValueError("there must be at least orders * delays samples")
    if not (np.all(np.isfinite(x)) and np.all(np.isfinite(y))):
        raise ValueError("samples and output must be finite")
    n = x.size
    # x = u 2^s exactly with |u| < 1/sqrt(2), so no power of u overflows (ADR 0802)
    s = _exponent(x) + 2
    u = _ldexp(x, np.full(n, -s, dtype=np.intc))
    r = np.abs(u)
    basis = np.zeros((n, k * d), dtype=np.complex128)
    for q in range(d):  # delay q outer, order inner, as the model sums
        g = np.ones(n - q)
        for j in range(k):
            basis[q:, q * k + j] = u[: n - q] * g
            g = g * r[: n - q]
    # Each column and the output divided by 2^e, e the exponent of its largest part: exact.
    shift = np.array([_exponent(basis[:, j]) for j in range(k * d)], dtype=np.int64)
    basis = _ldexp(basis, -shift.astype(np.intc))
    e = _exponent(y)
    y = _ldexp(y, np.full(n, -e, dtype=np.intc))
    qm, rm = np.linalg.qr(basis)
    size = np.abs(np.diag(rm))
    if np.any(size <= 2.0**-40 * np.max(size)):  # rank deficient, as a constant envelope is
        raise ValueError("the samples do not determine the coefficients")
    z = np.linalg.solve(rm, qm.conj().T @ y)
    # column q k + j is x |x|^j = 2^(s (j + 1)) u |u|^j; the exponent fits an int for any basis
    # that fits in memory
    back = e - shift - s * (np.arange(k * d, dtype=np.int64) % k + 1)
    with np.errstate(over="ignore"):
        a = _ldexp(z, back.astype(np.intc))
    return np.asarray(a.reshape(d, k).T, dtype=np.complex128)


def generalized_memory_polynomial(
    samples: ArrayLike,
    aligned: ArrayLike,
    lagging: ArrayLike | None = None,
    leading: ArrayLike | None = None,
) -> NDArray[np.complex128]:
    """Morgan's generalized memory polynomial: the memory polynomial of ``aligned`` plus
    ``b[k][q][m] x[n-q] |x[n-q-m-1]|^(k+1)`` for each ``lagging`` coefficient and
    ``c[k][q][m] x[n-q] |x[n-q+m+1]|^(k+1)`` for each ``leading`` one, ``x`` 0 outside the
    record (conventions: Channel, Amplifier models; ADR 0796)."""
    x = _envelope(samples)
    a = _coefficient_table(aligned, "aligned", 2)
    tables = [
        (_coefficient_table(t, name, 3), sign)
        for t, name, sign in ((lagging, "lagging", 1), (leading, "leading", -1))
        if t is not None
    ]
    y = _memory_sum(x, a)
    n = x.size
    u, s, ex = _scaled(x)
    with np.errstate(over="ignore", invalid="ignore"):  # a term past the doubles is infinite
        for b, sign in tables:  # lagging then leading; delay q, shift m, order k, as specified
            for q in range(min(b.shape[1], n)):
                v, ev = u[: n - q], ex[: n - q]
                for m in range(b.shape[2]):
                    j = np.arange(q, n) - (q + sign * (m + 1))  # the envelope's sample
                    inside = (j >= 0) & (j < n)
                    e = np.zeros(n - q)
                    e[inside] = s[j[inside]]
                    ee = np.zeros(n - q, dtype=ex.dtype)
                    ee[inside] = ex[j[inside]]
                    g = e.copy()
                    for k in range(b.shape[0]):
                        y[q:] += _ldexp(b[k, q, m] * v * g, ev + (k + 1) * ee)
                        g = g * e
    return y


def _scaled(
    x: NDArray[np.complex128],
) -> tuple[NDArray[np.complex128], NDArray[np.float64], NDArray[np.intc]]:
    """``x = u 2^e`` with ``|u|`` in [1/2, 1), exactly; ``e = 0`` where ``|x|`` is 0, infinite
    or NaN, as where finite parts have a modulus past the doubles. Returns ``u``, ``|u|`` and
    ``e``: products of these cannot leave the doubles before ``e`` is put back (ADR 0800)."""
    m, e = np.frexp(np.abs(x))
    e = np.where(np.isfinite(m), e, 0).astype(np.intc)  # frexp gives -1 there
    return _ldexp(x, -e), m, e


def _ldexp(z: NDArray[np.complex128], e: NDArray[np.intc]) -> NDArray[np.complex128]:
    """``z 2^e``, each part on its own, so an infinite part does not make the other NaN."""
    out = np.empty(z.shape, dtype=np.complex128)
    out.real = np.ldexp(z.real, e)
    out.imag = np.ldexp(z.imag, e)
    return out


def _coefficient_table(table: ArrayLike, name: str, ndim: int) -> NDArray[np.complex128]:
    """A non-empty, finite, complex coefficient table of ``ndim`` axes (ADRs 0647, 0796)."""
    try:
        a = sample_values(np.asarray(table), name).astype(np.complex128)
    except (TypeError, ValueError):
        raise ValueError(f"{name} must be a table of equal rows of numbers") from None
    if ndim == 2 and (a.ndim != 2 or a.shape[0] == 0 or a.shape[1] == 0):
        raise ValueError(f"{name} must be 2-D with at least one row and one column")
    if ndim == 3 and (a.ndim != 3 or 0 in a.shape):
        raise ValueError(f"{name} must be 3-D with every axis at least 1")
    if not np.all(np.isfinite(a)):
        raise ValueError(f"{name} must be finite")
    return a


def _memory_sum(x: NDArray[np.complex128], a: NDArray[np.complex128]) -> NDArray[np.complex128]:
    """The memory polynomial's double sum (ADR 0647)."""
    n = x.size
    u, s, ex = _scaled(x)
    y = np.zeros(n, dtype=np.complex128)
    with np.errstate(over="ignore", invalid="ignore"):  # a term past the doubles is infinite
        for q in range(min(a.shape[1], n)):  # delay q outer, order k inner, as specified
            v, ev = u[: n - q], ex[: n - q]
            g = np.ones(n - q)
            for k in range(a.shape[0]):
                y[q:] += _ldexp(a[k, q] * v * g, (k + 1) * ev)
                g = g * s[: n - q]
    return y


def color_noise(white: ArrayLike, exponent: float) -> NDArray[np.float64]:
    """Shape real white samples to a ``1/f**exponent`` power spectrum: DFT bin ``k`` scaled by
    ``min(k, N - k)**(-exponent/2)``, bin 0 by 0 (conventions: Colored noise; ADR 0318)."""
    x = reals(white, "white")
    if x.ndim != 1:
        raise ValueError("white must be one-dimensional")
    if not np.all(np.isfinite(x)):
        raise ValueError("white must be finite")
    e = real(exponent, "exponent")
    if x.size == 0:
        return x.copy()
    top = float(np.max(np.abs(x)))
    if top == 0:
        return np.zeros(x.size)
    s = math.frexp(top)[1] - 1  # shaped at 2^-s, so the DFT's sums cannot overflow (ADR 0637)
    k = np.arange(x.size // 2 + 1, dtype=np.float64)
    g = np.zeros(k.size)
    g[1:] = k[1:] ** (-e / 2)
    with np.errstate(over="ignore"):  # an output past the largest double is ±inf, as in IEEE
        y: NDArray[np.float64] = np.ldexp(np.fft.irfft(np.fft.rfft(np.ldexp(x, -s)) * g, x.size), s)
    return y


def dc_offset(samples: ArrayLike, offset: complex) -> NDArray[np.complex128]:
    """``samples + offset`` (conventions: Channel, DC offset)."""
    x = np.asarray(samples)
    x = sample_values(x, "samples")
    if x.ndim != 1:
        raise ValueError("samples must be one-dimensional")
    c = complex_value(offset, "offset")
    # in double: float32 or complex64 samples would add in single precision (ADR 0987)
    return np.asarray(x.astype(np.complex128) + c, dtype=np.complex128)
