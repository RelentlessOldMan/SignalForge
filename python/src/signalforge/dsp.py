"""Convolution, upsampling, root-raised-cosine pulse shaping, FIR and IIR design and filtering.

Definitions are in docs/conventions.md (Pulse shaping, FIR filters, IIR filters),
docs/adr/0007-pulse-shaping-channel-evm.md, docs/adr/0010-fir-design-streaming.md and
docs/adr/0014-iir-filters.md.
"""

from __future__ import annotations

import cmath
import math
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from typing import Any, cast

import numpy as np
from numpy.typing import ArrayLike, NDArray

from . import units
from ._checks import count, flag, real, real_values, reals, sample_values
from .spectral import window as _window


def _vector(x: ArrayLike, what: str) -> NDArray[np.complex128] | NDArray[np.float64]:
    a = np.asarray(x)
    if a.ndim != 1 or a.size == 0:
        raise ValueError(f"{what} must be a non-empty 1-D array")
    a = sample_values(a, what)  # bools, strings and times are not numbers (ADR 0622)
    if np.iscomplexobj(a):
        return np.asarray(a, dtype=np.complex128)
    return np.asarray(a, dtype=np.float64)


def convolve(x: ArrayLike, h: ArrayLike) -> NDArray[np.complex128] | NDArray[np.float64]:
    """Full linear convolution ``y[n] = sum h[k] x[n-k]``, length ``len(x) + len(h) - 1``."""
    y = np.convolve(_vector(x, "x"), _vector(h, "h"))
    return cast("NDArray[np.complex128] | NDArray[np.float64]", y)


def cross_correlation(x: ArrayLike, y: ArrayLike) -> NDArray[np.complex128] | NDArray[np.float64]:
    """``r[k] = sum x[n+k] conj(y[n])`` for lags ``-(M-1) ... N-1``, lag 0 at index ``M - 1``,
    unscaled (conventions: Cross-correlation; ADR 0190)."""
    a = _vector(x, "x")
    b = _vector(y, "y")
    if not (np.all(np.isfinite(a)) and np.all(np.isfinite(b))):
        raise ValueError("x and y must be finite")
    # x over 2^sx and y over 2^sy, each its largest part's exponent past 250, exactly, so no
    # product or sum passes the doubles or loses digits below them; each lag is scaled back by
    # 2^(sx + sy) once, bit for bit wherever neither exponent passed 250 (ADR 0832)
    sa, sb = _correlation_scale(a), _correlation_scale(b)
    r = np.convolve(_ldexp_parts(a, -sa), np.conj(_ldexp_parts(b, -sb)[::-1]))
    with np.errstate(over="ignore"):  # a lag past the doubles is inf
        r = _ldexp_parts(r, sa + sb)
    if np.iscomplexobj(r):
        return np.asarray(r, dtype=np.complex128)
    return np.asarray(r, dtype=np.float64)


def ambiguity_function(samples: ArrayLike, frequencies: ArrayLike) -> NDArray[np.complex128]:
    """The narrowband ambiguity function, one row per Doppler frequency ``f`` in cycles per sample
    and one column per lag ``-(N-1) ... N-1``, lag 0 at column ``N - 1`` (conventions: Ambiguity
    function; ADR 0916): ``A[f, k] = sum x[n+k] exp(j 2 pi f (n+k)) conj(x[n])``, the
    :func:`cross_correlation` of the Doppler-shifted signal with the signal, unscaled."""
    x = _vector(samples, "samples")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    f = _vector(frequencies, "frequencies")
    if np.iscomplexobj(f) or not np.all(np.isfinite(f)):
        raise ValueError("frequencies must be real and finite")
    n = np.arange(x.size)
    out = np.empty((f.size, 2 * x.size - 1), dtype=np.complex128)
    for row, fd in enumerate(f):
        # the phase in turns, reduced to [0, 1) before the angle is formed
        turns = fd * n
        turns -= np.floor(turns)
        out[row] = cross_correlation(x * np.exp(2j * np.pi * turns), x)
    return out


def autocorrelation(
    samples: ArrayLike, max_lag: int | None = None, *, scaling: str = "biased"
) -> NDArray[np.complex128] | NDArray[np.float64]:
    """``r[k] = sum x[n+k] conj(x[n])`` for lags ``0 ... max_lag``, scaled ``"biased"`` (1/N),
    ``"unbiased"`` (1/(N - k)) or ``"none"`` (conventions: Pulse shaping, Autocorrelation;
    ADR 0148)."""
    x = _vector(samples, "samples")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    n = x.size
    top = n - 1 if max_lag is None else count(max_lag, "max_lag")
    if top > n - 1:
        raise ValueError("max_lag must be at most len(samples) - 1")
    if scaling not in ("biased", "unbiased", "none"):
        raise ValueError('scaling must be "biased", "unbiased" or "none"')
    # the samples over 2^s, s the largest part's exponent past 250, exactly, so no product or sum
    # passes the doubles or loses digits below them; each lag is scaled back by 2^(2s) once, bit
    # for bit wherever the exponent did not pass 250 (ADR 0827)
    s = _correlation_scale(x)
    x = _ldexp_parts(x, -s)
    r = np.array([np.sum(x[k:] * np.conj(x[: n - k])) for k in range(top + 1)], dtype=x.dtype)
    r[0] = np.sum(x.real * x.real + x.imag * x.imag)  # exactly real, whatever the FMA does
    if scaling == "biased":
        r = r / n
    elif scaling == "unbiased":
        r = r / (n - np.arange(top + 1))
    with np.errstate(over="ignore"):  # a lag past the doubles is inf
        r = _ldexp_parts(r, 2 * s)
    return cast("NDArray[np.complex128] | NDArray[np.float64]", r)


def _abs2(z: complex | float) -> float:
    """``|z|^2`` as ``re^2 + im^2``, as C# computes it; ``abs(z)^2`` rounds the hypot first and
    can differ in the last bit (ADR 0835)."""
    return float(z.real * z.real + z.imag * z.imag)


def _correlation_scale(x: NDArray[Any]) -> int:
    """The exponent of ``x``'s largest part when it passes +-250, else 0 (ADRs 0827, 0832)."""
    big = float(np.max(np.maximum(np.abs(x.real), np.abs(x.imag))))
    e = math.frexp(big)[1] - 1 if big > 0 else 0
    return e if abs(e) > 250 else 0


def _ldexp_parts(x: NDArray[Any], s: int) -> NDArray[Any]:
    """``x`` times ``2^s``, each part on its own, so a complex value is scaled exactly too."""
    if s == 0:
        return x
    if np.iscomplexobj(x):
        y = np.empty_like(x)
        y.real = np.ldexp(x.real, s)
        y.imag = np.ldexp(x.imag, s)
        return y
    return np.asarray(np.ldexp(x, s), dtype=x.dtype)


@dataclass(frozen=True, eq=False)
class Levinson:
    """The prediction-error filter (``a[0] = 1``), the reflection coefficients and the final
    prediction error from Levinson-Durbin (conventions: Pulse shaping, Linear prediction;
    ADR 0149)."""

    coefficients: NDArray[np.complex128] | NDArray[np.float64]
    reflection: NDArray[np.complex128] | NDArray[np.float64]
    error: float


def levinson(r: ArrayLike, order: int) -> Levinson:
    """Solve the Toeplitz normal equations of the autocorrelation ``r`` for the order-``order``
    prediction-error filter ``e[n] = sum a[j] x[n-j]``, ``a[0] = 1``."""
    lags = _vector(r, "r")
    if not np.all(np.isfinite(lags)):
        raise ValueError("r must be finite")
    p = count(order, "order")
    if p < 1:
        raise ValueError("order must be at least 1")
    if lags.size < p + 1:
        raise ValueError("r must have at least order + 1 lags")
    if np.iscomplexobj(lags) and lags[0].imag != 0:
        raise ValueError("r[0] must be real")
    if not float(lags[0].real) > 0:
        raise ValueError("r[0] must be positive")
    # the lags over 2^s of their largest part, exactly: the filter and reflections do not change
    # with scale, so no product a[j] r[m-j] leaves the doubles, and the error is scaled back once
    # (ADR 0821)
    s = math.frexp(float(np.max(np.maximum(np.abs(lags.real), np.abs(lags.imag)))))[1] - 1
    if np.iscomplexobj(lags):
        lags = np.ldexp(lags.real, -s) + 1j * np.ldexp(lags.imag, -s)
    else:
        lags = np.ldexp(lags, -s)
    error = float(lags[0].real)
    a = np.zeros(p + 1, dtype=lags.dtype)
    a[0] = 1
    k = np.zeros(p, dtype=lags.dtype)
    for m in range(1, p + 1):
        acc = lags[m] + np.sum(a[1:m] * lags[m - 1 : 0 : -1])
        km = -acc / error
        if not abs(km) < 1:
            raise ValueError("r is not positive definite: a reflection coefficient has |k| >= 1")
        a[1:m] = a[1:m] + km * np.conj(a[m - 1 : 0 : -1])
        a[m] = km
        k[m - 1] = km
        error *= 1 - _abs2(km)
    return Levinson(
        cast("NDArray[np.complex128] | NDArray[np.float64]", a),
        cast("NDArray[np.complex128] | NDArray[np.float64]", k),
        math.ldexp(error, s),
    )


@dataclass(frozen=True, eq=False)
class ArOrderSelection:
    """Burg prediction errors for orders ``0 ... max_order``, Akaike's FPE and AIC, and the order
    minimizing each (conventions: AR order selection; ADR 0206)."""

    errors: NDArray[np.float64]
    fpe: NDArray[np.float64]
    aic: NDArray[np.float64]
    fpe_order: int
    aic_order: int


def ar_order_selection(samples: ArrayLike, max_order: int) -> ArOrderSelection:
    """Akaike's FPE ``s_p (N + p + 1)/(N - p - 1)`` and AIC ``N ln s_p + 2p`` from the Burg
    errors ``s_p`` (conventions: AR order selection; ADR 0206)."""
    x = _vector(samples, "samples")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    n = x.size
    top = count(max_order, "max_order")
    if top < 1:
        raise ValueError("max_order must be at least 1")
    if top > n - 2:
        raise ValueError("max_order must be at most the input length minus 2")
    fit = burg(x, top)
    # everything at a power-of-2 scale where no square leaves the doubles, then scaled back; the
    # AIC is ln of the scaled error plus 2e ln 2 where the error itself is not normal (ADR 0686)
    c, e = _power_of_two_scaled(x.astype(np.complex128))
    scaled = np.empty(top + 1)
    scaled[0] = float(np.sum(c.real**2 + c.imag**2)) / n
    for p in range(1, top + 1):
        scaled[p] = scaled[p - 1] * (1.0 - abs(fit.reflection[p - 1]) ** 2)
    orders = np.arange(top + 1, dtype=np.float64)
    fpe = scaled * (n + orders + 1) / (n - orders - 1)
    with np.errstate(over="ignore"):
        errors = np.ldexp(scaled, 2 * e)
        back = np.ldexp(fpe, 2 * e)
    normal = np.isfinite(errors) & (errors >= np.finfo(np.float64).tiny)
    ln = np.where(
        normal, np.log(np.where(normal, errors, 1.0)), np.log(scaled) + 2 * e * math.log(2)
    )
    aic = n * ln + 2 * orders
    return ArOrderSelection(errors, back, aic, int(np.argmin(fpe)), int(np.argmin(aic)))


def _power_of_two_scaled(x: NDArray[np.complex128]) -> tuple[NDArray[np.complex128], int]:
    """``x / 2^e`` and ``e``, the exponent of the largest real or imaginary part, so no square
    leaves the doubles; ``e = 0`` for all-zero samples. The scaling is exact (ADR 0686)."""
    top = float(np.max(np.maximum(np.abs(x.real), np.abs(x.imag)), initial=0.0))
    e = 0 if top == 0 else math.frexp(top)[1] - 1
    return np.ldexp(x.real, -e) + 1j * np.ldexp(x.imag, -e), e


def burg(samples: ArrayLike, order: int) -> Levinson:
    """Burg's method: the order-``order`` prediction-error filter fitted to the forward and
    backward prediction errors of ``samples`` (conventions: Burg AR fit; ADR 0205)."""
    x = _vector(samples, "samples")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    n = x.size
    p = count(order, "order")
    if p < 1:
        raise ValueError("order must be at least 1")
    if p >= n:
        raise ValueError("order must be below the input length")
    f, e = _power_of_two_scaled(x.astype(np.complex128))
    b = f.copy()
    a = np.ones(1, dtype=np.complex128)
    k = np.zeros(p, dtype=np.complex128)
    error = float(np.sum(f.real**2 + f.imag**2)) / n
    for m in range(p):
        fw, bw = f[1:], b[:-1]
        energy = float(np.sum(fw.real**2 + fw.imag**2 + bw.real**2 + bw.imag**2))
        if not energy > 0:
            raise ValueError("the prediction errors vanish: the record is perfectly predictable")
        km = -2.0 * complex(np.sum(fw * np.conj(bw))) / energy
        if not abs(km) < 1:
            raise ValueError("a reflection coefficient has |k| >= 1: the record is predictable")
        f, b = fw + km * bw, bw + np.conj(km) * fw
        a = np.append(a, 0.0)
        a = a + km * np.conj(a[::-1])
        k[m] = km
        error *= 1.0 - _abs2(km)
    with np.errstate(over="ignore"):  # an error past the doubles is +inf, or 0 (ADR 0686)
        error = float(np.ldexp(error, 2 * e))
    if np.iscomplexobj(x):
        return Levinson(a, k, error)
    return Levinson(a.real.copy(), k.real.copy(), error)


def lpc_cepstrum(
    coefficients: ArrayLike, error: float, num_coefficients: int
) -> NDArray[np.complex128] | NDArray[np.float64]:
    """The cepstrum ``c_0 ... c_{num-1}`` of the all-pole model ``sigma / A(z)``: the series of
    ``ln(sigma / A)`` (conventions: LPC cepstrum; ADR 0207)."""
    a = _vector(coefficients, "coefficients")
    if not np.all(np.isfinite(a)):
        raise ValueError("coefficients must be finite")
    if a[0] != 1:
        raise ValueError("coefficients[0] must be 1")
    e = real(error, "error")
    if not (e > 0 and np.isfinite(e)):
        raise ValueError("error must be positive and finite")
    m = count(num_coefficients, "num_coefficients")
    if m < 1:
        raise ValueError("num_coefficients must be at least 1")
    p = a.size - 1
    c = np.zeros(m, dtype=a.dtype)
    c[0] = 0.5 * np.log(e)
    for n in range(1, m):
        acc = -a[n] if n <= p else 0.0
        for k in range(max(1, n - p), n):
            acc -= k * c[k] * a[n - k] / n
        c[n] = acc
    return cast("NDArray[np.complex128] | NDArray[np.float64]", c)


def line_spectral_frequencies(coefficients: ArrayLike) -> NDArray[np.float64]:
    """The ``p`` line spectral frequencies of a real minimum-phase prediction-error filter, in
    radians per sample, ascending (conventions: Line spectral frequencies; ADR 0208)."""
    a = _vector(coefficients, "coefficients")
    if np.iscomplexobj(a):
        raise ValueError("coefficients must be real")
    if not np.all(np.isfinite(a)):
        raise ValueError("coefficients must be finite")
    if a[0] != 1:
        raise ValueError("coefficients[0] must be 1")
    p = a.size - 1
    if p < 1:
        raise ValueError("the filter must have order at least 1")
    ext = np.append(a, 0.0)
    shifts = (p + 1) / 2 - np.arange(p + 2)
    grid = 256 * (p + 1)
    roots: list[float] = []
    for poly, trig in ((ext + ext[::-1], math.cos), (ext - ext[::-1], math.sin)):

        def above(
            w: float, poly: NDArray[np.float64] = poly, trig: Callable[[float], float] = trig
        ) -> bool:
            return sum(float(c) * trig(w * float(s)) for c, s in zip(poly, shifts, strict=True)) > 0

        prev_w = math.pi / grid
        prev = above(prev_w)
        for i in range(2, grid):
            w = math.pi * i / grid
            now = above(w)
            if now != prev:
                lo, hi = prev_w, w
                for _ in range(200):
                    mid = 0.5 * (lo + hi)
                    if mid in (lo, hi):
                        break
                    if above(mid) == prev:
                        lo = mid
                    else:
                        hi = mid
                roots.append(0.5 * (lo + hi))
            prev_w, prev = w, now
    if len(roots) != p:
        raise ValueError("the filter is not minimum phase: found other than order roots")
    return np.array(sorted(roots), dtype=np.float64)


def lsf_to_lpc(frequencies: ArrayLike) -> NDArray[np.float64]:
    """The prediction-error filter whose line spectral frequencies are ``frequencies``, the
    inverse of ``line_spectral_frequencies`` (conventions: LSF to prediction filter; ADR 0209)."""
    w = _vector(frequencies, "frequencies")
    if np.iscomplexobj(w):
        raise ValueError("frequencies must be real")
    if not np.all(np.isfinite(w)):
        raise ValueError("frequencies must be finite")
    if not (w[0] > 0 and w[-1] < math.pi):
        raise ValueError("frequencies must lie in (0, pi)")
    if np.any(np.diff(w) <= 0):
        raise ValueError("frequencies must be strictly ascending")
    p = w.size
    poly_p = np.array([1.0, 1.0]) if p % 2 == 0 else np.array([1.0])
    poly_q = np.array([1.0, -1.0]) if p % 2 == 0 else np.array([1.0, 0.0, -1.0])
    for i, wi in enumerate(w):
        factor = np.array([1.0, -2.0 * math.cos(float(wi)), 1.0])
        if i % 2 == 0:
            poly_p = np.convolve(poly_p, factor)
        else:
            poly_q = np.convolve(poly_q, factor)
    a = 0.5 * (poly_p + poly_q)
    return np.asarray(a[: p + 1], dtype=np.float64)


def reflection_to_lpc(reflection: ArrayLike) -> NDArray[np.complex128] | NDArray[np.float64]:
    """The prediction-error filter of the reflection coefficients ``k_1 ... k_p``, by the
    step-up recursion (conventions: Reflection coefficients and prediction filters; ADR 0210)."""
    k = _vector(reflection, "reflection")
    if not np.all(np.isfinite(k)):
        raise ValueError("reflection must be finite")
    if not np.all(np.abs(k) < 1):
        raise ValueError("every reflection coefficient must have |k| < 1")
    a = np.ones(1, dtype=k.dtype)
    for km in k:
        a = np.append(a, 0.0)
        a = a + km * np.conj(a[::-1])
    return cast("NDArray[np.complex128] | NDArray[np.float64]", a)


def lpc_to_reflection(coefficients: ArrayLike) -> NDArray[np.complex128] | NDArray[np.float64]:
    """The reflection coefficients of a prediction-error filter, by the step-down recursion
    (conventions: Reflection coefficients and prediction filters; ADR 0210)."""
    a = _vector(coefficients, "coefficients")
    if not np.all(np.isfinite(a)):
        raise ValueError("coefficients must be finite")
    if a[0] != 1:
        raise ValueError("coefficients[0] must be 1")
    p = a.size - 1
    if p < 1:
        raise ValueError("the filter must have order at least 1")
    k = np.zeros(p, dtype=a.dtype)
    cur = a.copy()
    for m in range(p, 0, -1):
        km = cur[m]
        if not abs(km) < 1:
            raise ValueError(
                "a reflection coefficient has |k| >= 1: the filter is not minimum phase"
            )
        k[m - 1] = km
        cur = (cur[:m] - km * np.conj(cur[m:0:-1])) / (1.0 - _abs2(km))
    return cast("NDArray[np.complex128] | NDArray[np.float64]", k)


def lattice_filter(
    samples: ArrayLike, reflection: ArrayLike
) -> NDArray[np.complex128] | NDArray[np.float64]:
    """The forward prediction error of the FIR lattice with reflection coefficients
    ``reflection``, from zero state (conventions: Lattice analysis filter; ADR 0211)."""
    x = _vector(samples, "samples")
    k = _vector(reflection, "reflection")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    if not np.all(np.isfinite(k)):
        raise ValueError("reflection must be finite")
    dtype = np.complex128 if np.iscomplexobj(x) or np.iscomplexobj(k) else np.float64
    f = x.astype(dtype)
    b = f.copy()
    for km in k:
        delayed = np.concatenate((np.zeros(1, dtype=dtype), b[:-1]))
        f, b = f + km * delayed, delayed + np.conj(km) * f
    return cast("NDArray[np.complex128] | NDArray[np.float64]", f)


def lattice_synthesis(
    excitation: ArrayLike, reflection: ArrayLike
) -> NDArray[np.complex128] | NDArray[np.float64]:
    """The all-pole lattice ``1/A(z)`` with reflection coefficients ``reflection``, driven by
    ``excitation`` from zero state (conventions: Lattice synthesis filter; ADR 0212)."""
    e = _vector(excitation, "excitation")
    k = _vector(reflection, "reflection")
    if not np.all(np.isfinite(e)):
        raise ValueError("excitation must be finite")
    if not np.all(np.isfinite(k)):
        raise ValueError("reflection must be finite")
    is_complex = np.iscomplexobj(e) or np.iscomplexobj(k)
    ks = [complex(v) for v in k] if is_complex else [float(v.real) for v in k]
    p = len(ks)
    state: list[Any] = [0.0] * p
    out: list[Any] = []
    for v in e:
        f: Any = complex(v) if is_complex else float(v.real)
        for m in range(p, 0, -1):
            f = f - ks[m - 1] * state[m - 1]
            if m < p:
                state[m] = state[m - 1] + ks[m - 1].conjugate() * f
        if p > 0:
            state[0] = f
        out.append(f)
    return cast(
        "NDArray[np.complex128] | NDArray[np.float64]",
        np.array(out, dtype=np.complex128 if is_complex else np.float64),
    )


def ar_spectral_flatness(reflection: ArrayLike) -> float:
    """The spectral flatness of the AR model with reflection coefficients ``reflection``,
    ``prod(1 - |k|^2)`` (conventions: Spectral flatness of an AR model; ADR 0213)."""
    k = _vector(reflection, "reflection")
    if not np.all(np.isfinite(k)):
        raise ValueError("reflection must be finite")
    if not np.all(np.abs(k) < 1):
        raise ValueError("every reflection coefficient must have |k| < 1")
    return float(np.prod(1.0 - (k.real**2 + k.imag**2)))


def reflection_to_autocorrelation(
    reflection: ArrayLike, power: float, lags: int
) -> NDArray[np.complex128] | NDArray[np.float64]:
    """The autocorrelation ``r[0 ... lags]`` of the AR model with reflection coefficients
    ``reflection`` and zero-lag power ``power``: Levinson solved for ``r`` (conventions:
    Autocorrelation of an AR model; ADR 0214)."""
    k = _vector(reflection, "reflection")
    if not np.all(np.isfinite(k)):
        raise ValueError("reflection must be finite")
    if not np.all(np.abs(k) < 1):
        raise ValueError("every reflection coefficient must have |k| < 1")
    total = real(power, "power")
    if not (total > 0 and np.isfinite(total)):
        raise ValueError("power must be positive and finite")
    n = count(lags, "lags")
    p = k.size
    r = np.zeros(n + 1, dtype=k.dtype)
    r[0] = total
    a = np.ones(1, dtype=k.dtype)
    error = total
    for m in range(1, n + 1):
        s = np.sum(a[1:] * r[m - 1 : m - a.size : -1]) if a.size > 1 else 0.0
        if m <= p:
            km = k[m - 1]
            r[m] = -km * error - s
            a = np.append(a, 0.0)
            a = a + km * np.conj(a[::-1])
            error *= 1 - _abs2(km)
        else:
            r[m] = -s
    return cast("NDArray[np.complex128] | NDArray[np.float64]", r)


def reflection_to_lar(reflection: ArrayLike) -> NDArray[np.float64]:
    """The log-area ratios ``ln((1 + k) / (1 - k))`` of real reflection coefficients
    (conventions: Log-area ratios; ADR 0215)."""
    k = _vector(reflection, "reflection")
    if np.iscomplexobj(k):
        raise ValueError("reflection must be real")
    if not np.all(np.isfinite(k)):
        raise ValueError("reflection must be finite")
    if not np.all(np.abs(k) < 1):
        raise ValueError("every reflection coefficient must have |k| < 1")
    return 2.0 * np.arctanh(k)


def lar_to_reflection(lar: ArrayLike) -> NDArray[np.float64]:
    """The reflection coefficients ``tanh(g / 2)`` of log-area ratios (conventions: Log-area
    ratios; ADR 0215)."""
    g = _vector(lar, "lar")
    if np.iscomplexobj(g):
        raise ValueError("lar must be real")
    if not np.all(np.isfinite(g)):
        raise ValueError("lar must be finite")
    return cast("NDArray[np.float64]", np.tanh(g / 2.0))


def reflection_to_arcsine(reflection: ArrayLike) -> NDArray[np.float64]:
    """The inverse sine coefficients ``arcsin k`` of real reflection coefficients, in radians
    (conventions: Inverse sine coefficients; ADR 0216)."""
    k = _vector(reflection, "reflection")
    if np.iscomplexobj(k):
        raise ValueError("reflection must be real")
    if not np.all(np.isfinite(k)):
        raise ValueError("reflection must be finite")
    if not np.all(np.abs(k) < 1):
        raise ValueError("every reflection coefficient must have |k| < 1")
    return np.arcsin(k)


def arcsine_to_reflection(arcsine: ArrayLike) -> NDArray[np.float64]:
    """The reflection coefficients ``sin theta`` of inverse sine coefficients (conventions:
    Inverse sine coefficients; ADR 0216)."""
    t = _vector(arcsine, "arcsine")
    if np.iscomplexobj(t):
        raise ValueError("arcsine must be real")
    if not np.all(np.isfinite(t)):
        raise ValueError("arcsine must be finite")
    if not np.all(np.abs(t) < math.pi / 2):
        raise ValueError("every arcsine coefficient must have |theta| < pi/2")
    return np.sin(t)


def _model_filter(coefficients: ArrayLike, name: str) -> NDArray[Any]:
    a = _vector(coefficients, name)
    if not np.all(np.isfinite(a)):
        raise ValueError(f"{name} must be finite")
    if a[0] != 1:
        raise ValueError(f"{name}[0] must be 1")
    return a


def lpc_to_autocorrelation(
    coefficients: ArrayLike, error: float, lags: int
) -> NDArray[np.complex128] | NDArray[np.float64]:
    """The autocorrelation ``r[0 ... lags]`` of the AR model ``error / |A|^2`` (conventions:
    Autocorrelation of a prediction-error filter; ADR 0220)."""
    a = _model_filter(coefficients, "coefficients")
    e = real(error, "error")
    if not (e > 0 and np.isfinite(e)):
        raise ValueError("error must be positive and finite")
    n = count(lags, "lags")
    if a.size == 1:
        r = np.zeros(n + 1, dtype=a.dtype)
        r[0] = e
        return cast("NDArray[np.complex128] | NDArray[np.float64]", r)
    k = lpc_to_reflection(a)
    return reflection_to_autocorrelation(k, e / float(np.prod(1.0 - (k.real**2 + k.imag**2))), n)


def itakura_saito(
    reference: ArrayLike, reference_error: float, test: ArrayLike, test_error: float
) -> float:
    """The Itakura-Saito distance from the AR model ``reference_error / |reference|^2`` to the
    model ``test_error / |test|^2``, in closed form (conventions: Itakura-Saito distance between
    AR models; ADR 0217)."""
    ar = _model_filter(reference, "reference")
    at = _model_filter(test, "test")
    er = real(reference_error, "reference_error")
    et = real(test_error, "test_error")
    if not (er > 0 and np.isfinite(er)):
        raise ValueError("reference_error must be positive and finite")
    if not (et > 0 and np.isfinite(et)):
        raise ValueError("test_error must be positive and finite")
    if at.size > 1:
        lpc_to_reflection(at)
    r = lpc_to_autocorrelation(ar, er, at.size - 1)
    q = 0.0
    for i in range(at.size):
        for j in range(at.size):
            rij = r[j - i] if j >= i else np.conj(r[i - j])
            q += float((at[i] * np.conj(at[j]) * rij).real)
    ratio = er / et
    if not 2.0**-1022 <= ratio < math.inf:  # past the doubles: a difference of logs (ADR 0892)
        return q / et - (math.log(er) - math.log(et)) - 1.0
    return q / et - math.log(ratio) - 1.0


def cepstral_distance(reference: ArrayLike, test: ArrayLike, num_coefficients: int) -> float:
    """The truncated cepstral distance between the AR models ``1/reference`` and ``1/test``,
    leaving out ``c_0`` (conventions: Cepstral distance between AR models; ADR 0218)."""
    ar = _model_filter(reference, "reference")
    at = _model_filter(test, "test")
    n = count(num_coefficients, "num_coefficients")
    if n < 1:
        raise ValueError("num_coefficients must be at least 1")
    for a in (ar, at):
        if a.size > 1:
            lpc_to_reflection(a)
    diff = lpc_cepstrum(ar, 1.0, n + 1)[1:] - lpc_cepstrum(at, 1.0, n + 1)[1:]
    return math.sqrt(float(np.sum(np.abs(diff) ** 2)))


def bandwidth_expansion(
    coefficients: ArrayLike, factor: float
) -> NDArray[np.complex128] | NDArray[np.float64]:
    """The filter ``a_j * factor**j``, ``A(z / factor)``: every root moves from ``p`` to
    ``factor * p`` (conventions: Bandwidth expansion; ADR 0219)."""
    a = _vector(coefficients, "coefficients")
    if not np.all(np.isfinite(a)):
        raise ValueError("coefficients must be finite")
    g = real(factor, "factor")
    if not (0 < g <= 1):
        raise ValueError("factor must be in (0, 1]")
    return a * g ** np.arange(a.size, dtype=np.float64)


@dataclass(frozen=True, eq=False)
class Schur:
    """The reflection coefficients and the final prediction error from the Schur recursion
    (conventions: Schur recursion; ADR 0221)."""

    reflection: NDArray[np.complex128] | NDArray[np.float64]
    error: float


def schur(r: ArrayLike, order: int) -> Schur:
    """The reflection coefficients and prediction error of the autocorrelation ``r`` by the Schur
    recursion, without forming the filter (conventions: Schur recursion; ADR 0221)."""
    lags = _vector(r, "r")
    if not np.all(np.isfinite(lags)):
        raise ValueError("r must be finite")
    p = count(order, "order")
    if p < 1:
        raise ValueError("order must be at least 1")
    if lags.size < p + 1:
        raise ValueError("r must have at least order + 1 lags")
    if np.iscomplexobj(lags) and lags[0].imag != 0:
        raise ValueError("r[0] must be real")
    error = float(lags[0].real)
    if not error > 0:
        raise ValueError("r[0] must be positive")
    u = lags[: p + 1].copy()
    v = lags[: p + 1].copy()
    k = np.zeros(p, dtype=lags.dtype)
    for m in range(1, p + 1):
        km = -u[m] / error
        if not abs(km) < 1:
            raise ValueError("r is not positive definite: a reflection coefficient has |k| >= 1")
        u_next = u[1:] + km * v[:-1]
        v[1:] = v[:-1] + np.conj(km) * u[1:]
        u[1:] = u_next
        k[m - 1] = km
        error *= 1 - _abs2(km)
    return Schur(cast("NDArray[np.complex128] | NDArray[np.float64]", k), error)


def cepstrum_to_lpc(
    cepstrum: ArrayLike, order: int
) -> NDArray[np.complex128] | NDArray[np.float64]:
    """The order-``order`` prediction-error filter of the cepstrum ``c_0, c_1, ...``, the
    inverse of ``lpc_cepstrum`` (conventions: Cepstrum to prediction filter; ADR 0222)."""
    c = _vector(cepstrum, "cepstrum")
    if not np.all(np.isfinite(c)):
        raise ValueError("cepstrum must be finite")
    p = count(order, "order")
    if p < 1:
        raise ValueError("order must be at least 1")
    if c.size < p + 1:
        raise ValueError("cepstrum must have at least order + 1 values")
    a = np.zeros(p + 1, dtype=c.dtype)
    a[0] = 1
    for n in range(1, p + 1):
        acc = -c[n]
        for k in range(1, n):
            acc -= k * c[k] * a[n - k] / n
        a[n] = acc
    return cast("NDArray[np.complex128] | NDArray[np.float64]", a)


def lagrange_fir(delay: float, order: int) -> NDArray[np.float64]:
    """The ``order + 1`` taps of the Lagrange interpolator that delays by ``delay`` samples from
    tap 0 (conventions: Lagrange fractional-delay FIR; ADR 0225)."""
    d = real(delay, "delay")
    if not math.isfinite(d):
        raise ValueError("delay must be finite")
    n = count(order, "order")
    if n < 1:
        raise ValueError("order must be at least 1")
    h = np.ones(n + 1)
    for k in range(n + 1):
        v = 1.0
        for m in range(n + 1):
            if m != k:
                v *= (d - m) / (k - m)
        h[k] = v
    if not np.isfinite(h).all():  # they came back infinite (ADR 0874)
        raise ValueError("delay is too far from 0 for this order: the taps are past the doubles")
    return h


def upsample(x: ArrayLike, factor: int) -> NDArray[np.complex128] | NDArray[np.float64]:
    """Each sample followed by ``factor - 1`` zeros."""
    a = _vector(x, "x")
    if count(factor, "factor") < 1:
        raise ValueError("factor must be at least 1")
    y = np.zeros(a.size * factor, dtype=a.dtype)
    y[::factor] = a
    return cast("NDArray[np.complex128] | NDArray[np.float64]", y)


def rrc_taps(beta: float, samples_per_symbol: int, span_symbols: int) -> NDArray[np.float64]:
    """Root-raised-cosine taps, ``span * sps + 1`` of them, scaled to unit energy."""
    if not 0 <= beta <= 1:
        raise ValueError("beta must be in [0, 1]")
    sps = count(samples_per_symbol, "samples_per_symbol")
    span = count(span_symbols, "span_symbols")
    if sps < 1:
        raise ValueError("samples_per_symbol must be at least 1")
    if span < 2 or span % 2:
        raise ValueError("span_symbols must be even and at least 2")
    n = span * sps + 1
    h = np.empty(n)
    for i in range(n):
        t = (i - (n - 1) / 2) / sps
        if t == 0:
            h[i] = 1 - beta + 4 * beta / math.pi
        elif abs(4 * beta * abs(t) - 1) < 1e-9:
            a = math.pi / (4 * beta)
            h[i] = (
                beta
                / math.sqrt(2)
                * ((1 + 2 / math.pi) * math.sin(a) + (1 - 2 / math.pi) * math.cos(a))
            )
        else:
            num = math.sin(math.pi * t * (1 - beta)) + 4 * beta * t * math.cos(
                math.pi * t * (1 + beta)
            )
            h[i] = num / (math.pi * t * (1 - (4 * beta * t) ** 2))
    return np.asarray(h / math.sqrt(float(np.sum(h * h))), dtype=np.float64)


def gaussian_taps(bt: float, samples_per_symbol: int, span_symbols: int) -> NDArray[np.float64]:
    """Gaussian taps of 3 dB bandwidth ``bt`` symbol rates, ``span * sps + 1`` of them,
    ``exp(-(c t)^2 / 2)`` with ``c = 2 pi bt / sqrt(ln 2)``, scaled to unit sum (conventions: Pulse
    shaping, Gaussian taps; ADR 0863)."""
    b = real(bt, "bt")
    if b <= 0:
        raise ValueError("bt must be positive")
    sps = count(samples_per_symbol, "samples_per_symbol")
    span = count(span_symbols, "span_symbols")
    if sps < 1:
        raise ValueError("samples_per_symbol must be at least 1")
    if span < 2 or span % 2:
        raise ValueError("span_symbols must be even and at least 2")
    c = 2 * math.pi * b / math.sqrt(math.log(2))
    if math.isinf(c):
        raise ValueError("bt is too large")
    n = span * sps + 1
    u = c * ((np.arange(n) - (n - 1) / 2) / sps)
    with np.errstate(over="ignore"):  # far from the centre u*u overflows and exp(-inf) is 0
        h = np.exp(-(u * u) / 2)
    out: NDArray[np.float64] = h / np.sum(h)
    return out


def pulse_shape(
    symbols: ArrayLike, taps: ArrayLike, samples_per_symbol: int
) -> NDArray[np.complex128] | NDArray[np.float64]:
    """``convolve(upsample(symbols, sps), taps)``; symbol ``k`` peaks at ``k*sps + (N-1)/2``."""
    return convolve(upsample(symbols, samples_per_symbol), taps)


def _fir_design(
    num_taps: int,
    ideal: list[tuple[float, float]],
    reference: float,
    window: str,
    beta: float | None,
) -> NDArray[np.float64]:
    """``sum sign * 2nu sinc(2nu t)`` over ``ideal`` (pairs ``(sign, nu)``), windowed, then scaled
    to unit zero-phase gain at the normalized ``reference`` frequency."""
    n = count(num_taps, "num_taps")
    if n < 1:
        raise ValueError("num_taps must be at least 1")
    t = np.arange(n, dtype=np.float64) - (n - 1) / 2
    d = np.zeros(n)
    for sign, nu in ideal:
        d += sign * 2 * nu * np.sinc(2 * nu * t)
    h = d * _window(window, n, symmetric=True, beta=beta)
    gain = float(np.sum(h * np.cos(2 * np.pi * reference * t)))
    if not abs(gain) > 1e-6 * float(np.sum(np.abs(h))):
        raise ValueError("too few taps: the design has almost no gain at its reference frequency")
    return np.asarray(h / gain, dtype=np.float64)


def _rate(sample_rate: float) -> float:
    fs = real(sample_rate, "sample_rate")
    if fs <= 0:
        raise ValueError("sample_rate must be positive")
    return fs


def _band_edge(f: float, fs: float, what: str) -> float:
    """``f/fs`` for a frequency strictly between 0 and ``fs/2``."""
    f = real(f, what)
    if not 0 < f < fs / 2:
        raise ValueError(f"{what} must be between 0 and sample_rate/2")
    return f / fs


def fir_lowpass(
    num_taps: int,
    cutoff: float,
    sample_rate: float,
    window: str = "hamming",
    beta: float | None = None,
) -> NDArray[np.float64]:
    """Windowed-sinc low-pass taps with unit gain at DC."""
    nu = _band_edge(cutoff, _rate(sample_rate), "cutoff")
    return _fir_design(num_taps, [(1.0, nu)], 0.0, window, beta)


def fir_highpass(
    num_taps: int,
    cutoff: float,
    sample_rate: float,
    window: str = "hamming",
    beta: float | None = None,
) -> NDArray[np.float64]:
    """Windowed-sinc high-pass taps with unit gain at ``sample_rate/2``; ``num_taps`` odd."""
    nu = _band_edge(cutoff, _rate(sample_rate), "cutoff")
    if count(num_taps, "num_taps") % 2 == 0:
        raise ValueError("a high-pass needs an odd num_taps")
    return _fir_design(num_taps, [(1.0, 0.5), (-1.0, nu)], 0.5, window, beta)


def fir_bandpass(
    num_taps: int,
    low: float,
    high: float,
    sample_rate: float,
    window: str = "hamming",
    beta: float | None = None,
) -> NDArray[np.float64]:
    """Windowed-sinc band-pass taps with unit gain at the band center ``(low + high)/2``."""
    fs = _rate(sample_rate)
    lo = _band_edge(low, fs, "low")
    hi = _band_edge(high, fs, "high")
    if lo >= hi:
        raise ValueError("low must be below high")
    return _fir_design(num_taps, [(1.0, hi), (-1.0, lo)], (lo + hi) / 2, window, beta)


def kaiser_parameters(
    attenuation_db: float, transition_width: float, sample_rate: float
) -> tuple[int, float]:
    """``(num_taps, beta)`` for a Kaiser-window design, from Kaiser's formulas (conventions)."""
    fs = _rate(sample_rate)
    a = real(attenuation_db, "attenuation_db")
    if a <= 0:
        raise ValueError("attenuation_db must be positive")
    dw = 2 * math.pi * _band_edge(transition_width, fs, "transition_width")
    if a > 50:
        beta = 0.1102 * (a - 8.7)
    elif a >= 21:
        beta = 0.5842 * (a - 21) ** 0.4 + 0.07886 * (a - 21)
    else:
        beta = 0.0
    # A <= 8 gives M = 0 for any width; above it, a width whose dw rounds to 0 needs M = inf
    q = 0.0 if a <= 8 else (a - 8) / (2.285 * dw) if dw > 0 else math.inf
    if not q <= 2**31 - 2:  # ceil(q) >= 2^31 - 1
        raise ValueError("transition_width is too narrow for any filter length")
    order = math.ceil(q)
    return order + 1, beta


EQUIRIPPLE_KINDS = ("filter", "hilbert", "differentiator")


def _equiripple_grid(
    num_taps: int,
    bands: ArrayLike,
    desired: ArrayLike,
    sample_rate: float,
    weights: ArrayLike | None,
    grid_density: int,
    kind: str,
) -> tuple[int, NDArray[np.float64], NDArray[np.float64], NDArray[np.float64], NDArray[np.int64]]:
    """Checked arguments as ``(L, nu, T, W, band index)`` on the grid (conventions): the target
    amplitude and the error weight at each point."""
    if kind not in EQUIRIPPLE_KINDS:
        raise ValueError(f"unknown kind {kind!r}; known: {', '.join(EQUIRIPPLE_KINDS)}")
    anti = kind != "filter"
    n = count(num_taps, "num_taps")
    if not (2 if anti else 1) <= n <= 1001:
        raise ValueError(f"num_taps must be in [{2 if anti else 1}, 1001] for kind {kind!r}")
    density = count(grid_density, "grid_density")
    if not 1 <= density <= 64:
        raise ValueError("grid_density must be in [1, 64]")
    fs = _rate(sample_rate)
    b = reals(bands, "bands")
    if b.ndim != 1 or b.size < 2 or b.size % 2 or not np.all(np.isfinite(b)):
        raise ValueError("bands must be a finite 1-D array of edge pairs")
    if b[0] < 0 or b[-1] > fs / 2 or np.any(np.diff(b) <= 0):
        raise ValueError("band edges must increase strictly from >= 0 to <= sample_rate/2")
    nb = b.size // 2
    d = reals(desired, "desired")
    if d.shape != (nb,) or not np.all(np.isfinite(d)):
        raise ValueError("desired must have one finite value per band")
    w = np.ones(nb) if weights is None else reals(weights, "weights")
    if w.shape != (nb,) or not np.all(np.isfinite(w)) or np.any(w <= 0):
        raise ValueError("weights must have one positive finite value per band")
    odd = n % 2 == 1
    # Q = 0 at 0.5 for types II and III, at 0 for III and IV: the target must be 0 there.
    if odd == anti and b[-1] == fs / 2 and d[-1] != 0:
        raise ValueError("num_taps and kind give zero gain at sample_rate/2: desired must be 0")
    if kind == "hilbert" and b[0] == 0 and d[0] != 0:
        raise ValueError("a Hilbert transformer has zero gain at 0: desired must be 0 there")
    big_l = (n - 1) // 2 if anti and odd else (n + 1) // 2 if odd else n // 2
    step = 0.5 / (density * big_l)
    nu: list[float] = []
    dd: list[float] = []
    ww: list[float] = []
    bi: list[int] = []
    for j in range(nb):
        lo, hi = b[2 * j] / fs, b[2 * j + 1] / fs
        m = math.ceil((hi - lo) / step)
        for i in range(m + 1):
            v = hi if i == m else lo + (hi - lo) * i / m
            if (v == 0.5 and odd == anti) or (v == 0 and anti):
                continue
            nu.append(v)
            if kind == "differentiator" and d[j] != 0:
                dd.append(-2 * math.pi * v * float(d[j]))
                ww.append(float(w[j]) / (2 * math.pi * v))
            else:
                dd.append(float(d[j]))
                ww.append(float(w[j]))
            bi.append(j)
    if len(nu) < big_l + 1:
        raise ValueError("the bands are too narrow for num_taps: too few grid points")
    return big_l, np.array(nu), np.array(dd), np.array(ww), np.array(bi, dtype=np.int64)


def _extrema(
    e: NDArray[np.float64], band: NDArray[np.int64], want: int, ext: NDArray[np.int64], s: float
) -> list[int]:
    """The new extremal set from the error on the grid (conventions: Equiripple design): the old
    set's points ``ext`` always count, with alternating signs starting at ``s``."""
    g = e.size
    sgn = np.sign(e)
    sgn[ext] = s * (-1.0) ** np.arange(ext.size)
    same_left = np.zeros(g, dtype=bool)
    same_left[1:] = band[1:] == band[:-1]
    same_right = np.zeros(g, dtype=bool)
    same_right[:-1] = band[:-1] == band[1:]
    left = np.concatenate(([0.0], e[:-1]))
    right = np.concatenate((e[1:], [0.0]))
    up = (e > 0) & (~same_left | (e >= left)) & (~same_right | (e >= right))
    down = (e < 0) & (~same_left | (e <= left)) & (~same_right | (e <= right))
    found = up | down
    found[ext] = True  # E = ±δ at the old set, so the new set always alternates L + 1 times
    mag = np.abs(e)

    def merge(ks: list[int]) -> list[int]:
        out: list[int] = []
        for k in ks:
            if out and sgn[k] == sgn[out[-1]]:
                if mag[k] > mag[out[-1]]:
                    out[-1] = k
            else:
                out.append(k)
        return out

    cand = merge([int(k) for k in np.flatnonzero(found)])
    while len(cand) > want:
        if len(cand) == want + 1:
            cand.pop(0 if mag[cand[0]] <= mag[cand[-1]] else -1)
        else:
            smallest = min(range(len(cand)), key=lambda i: mag[cand[i]])
            cand.pop(smallest)
            cand = merge(cand)
    return cand


def _barycentric(
    xs: NDArray[np.float64],
    nodes: NDArray[np.float64],
    bary: NDArray[np.float64],
    vals: NDArray[np.float64],
) -> NDArray[np.float64]:
    """The interpolant through ``(nodes, vals)`` at ``xs``, with barycentric weights ``bary``."""
    out = np.empty(xs.size)
    for s in range(0, xs.size, 1024):  # chunks keep the matrix to a few MB
        t = xs[s : s + 1024, None] - nodes[None, :]
        hit = t == 0
        t[hit] = 1.0
        r = bary / t
        with np.errstate(divide="ignore", invalid="ignore"):  # ±inf as in IEEE; caught later
            p = (r @ vals) / r.sum(axis=1)
        rows, cols = np.nonzero(hit)
        p[rows] = vals[cols]
        out[s : s + 1024] = p
    return out


def fir_equiripple(
    num_taps: int,
    bands: ArrayLike,
    desired: ArrayLike,
    sample_rate: float,
    weights: ArrayLike | None = None,
    grid_density: int = 16,
    kind: str = "filter",
) -> NDArray[np.float64]:
    """Parks-McClellan (Remez exchange) taps: the minimax weighted error over ``bands`` (edge pairs
    in Hz) with piecewise-constant ``desired`` values, on the conventions' grid. ``kind`` is
    ``"filter"`` (symmetric taps, ``desired`` gains), ``"hilbert"`` (antisymmetric, ``desired`` 1
    is the Hilbert transformer) or ``"differentiator"`` (antisymmetric, ``desired`` 1 is the
    derivative per sample, the error relative to it)."""
    _, _, dd, _, _ = _equiripple_grid(
        num_taps, bands, desired, sample_rate, weights, grid_density, kind
    )
    n = int(num_taps)
    if np.all(dd == 0) or (kind == "filter" and n % 2 == 1 and np.all(dd == dd[0])):
        h = np.zeros(n)
        h[(n - 1) // 2] = dd[0]  # exact: only reached for odd n unless every value is 0
        return h
    done = _remez(n, bands, desired, sample_rate, weights, grid_density, kind)
    if done is None:
        raise ValueError(
            "the equiripple design is beyond double precision: its ripple is too small, or its "
            "gaps between bands too wide, for double taps to reach"
        )
    return done[0]


def _antisymmetric_taps(c: NDArray[np.float64], odd: bool) -> NDArray[np.float64]:
    """Types III and IV: the taps from the cosine coefficients of ``P`` (conventions)."""
    big_l = c.size
    z = np.concatenate((c, [0.0, 0.0]))
    if odd:
        a = (z[:big_l] - z[2 : big_l + 2]) / 2  # a_m, m = 1 … L
        a[0] = c[0] - z[2] / 2
        return np.concatenate((-a[::-1] / 2, [0.0], a / 2))
    b = (z[:big_l] - z[1 : big_l + 1]) / 2  # b_m, m = 1 … L
    b[0] = c[0] - z[1] / 2
    return np.concatenate((-b[::-1] / 2, b / 2))


def _scaled_start(
    big_l: int, nu: NDArray[np.float64], band: NDArray[np.int64], prior: NDArray[np.float64] | None
) -> NDArray[np.int64]:
    """The first extremal set (conventions: Equiripple design, reference scaling) from the
    smaller design's final set ``prior`` (its frequencies), or by grid index without one."""
    g = nu.size
    if prior is None:
        return np.array([(i * (g - 1)) // big_l for i in range(big_l + 1)], dtype=np.int64)
    s = np.concatenate(([0.0], np.cumsum(np.where(band[1:] == band[:-1], np.diff(nu), 0.0))))
    sp = np.interp(prior, nu, s)
    lp = sp.size - 1
    t = np.interp(np.arange(big_l + 1) * lp / big_l, np.arange(lp + 1, dtype=np.float64), sp)
    idx = np.searchsorted(s, t)
    out = np.empty(big_l + 1, dtype=np.int64)
    for i, k in enumerate(idx):
        out[i] = max(int(k), out[i - 1] + 1) if i else int(k)
    return np.minimum(out, g - 1 - (big_l - np.arange(big_l + 1)))


def _remez(
    n: int,
    bands: ArrayLike,
    desired: ArrayLike,
    sample_rate: float,
    weights: ArrayLike | None,
    grid_density: int,
    kind: str,
) -> tuple[NDArray[np.float64], NDArray[np.float64]] | None:
    """The exchange (conventions: Equiripple design): the taps and the final set's frequencies,
    or None if the design is beyond double precision."""
    big_l, nu, dd, ww, band = _equiripple_grid(
        n, bands, desired, sample_rate, weights, grid_density, kind
    )
    odd, anti = n % 2 == 1, kind != "filter"
    if anti:
        q = np.sin(2 * np.pi * nu) if odd else np.sin(np.pi * nu)
    else:
        q = np.ones_like(nu) if odd else np.cos(np.pi * nu)
    dp, wp, x = dd / q, ww * q, np.cos(2 * np.pi * nu)
    g = nu.size
    prior = None
    if big_l > 16:
        smaller = _remez(
            n - 2 * (big_l - (big_l + 1) // 2),
            bands,
            desired,
            sample_rate,
            weights,
            grid_density,
            kind,
        )
        prior = None if smaller is None else smaller[1]
    ext = _scaled_start(big_l, nu, band, prior)
    sign = (-1.0) ** np.arange(big_l + 1)
    slack = 1e-12 * float(np.max(np.abs(ww * dd)))
    for _ in range(250):
        xe = x[ext]
        diff = xe[:, None] - xe[None, :]
        np.fill_diagonal(diff, 1.0)
        logs = np.sum(np.log(np.abs(diff)), axis=1)
        gamma = np.prod(np.sign(diff), axis=1) * np.exp(logs.min() - logs)
        delta = float(np.dot(gamma, dp[ext]) / np.dot(gamma * sign, 1 / wp[ext]))
        values = dp[ext] - sign * delta / wp[ext]
        nodes, vals = xe[:big_l], values[:big_l]
        bary = gamma[:big_l] * (nodes - xe[big_l])

        e = wp * (dp - _barycentric(x, nodes, bary, vals))
        e[ext] = sign * delta  # exact at the set; the last point is not a node
        new = _extrema(e, band, big_l + 1, ext, 1.0 if delta >= 0 else -1.0)
        if len(new) < big_l + 1:
            break
        if np.array_equal(new, ext) or np.max(np.abs(e)) <= abs(delta) * (1 + 1e-9) + slack:
            # The cosine coefficients by a direct solve at the set: sampling P across the gaps
            # between bands would amplify rounding there (the interpolant is ill-conditioned).
            k = np.arange(big_l)
            a = np.empty((big_l + 1, big_l + 1))
            a[:, :big_l] = np.cos(2 * np.pi * np.outer(nu[ext], k))
            a[:, big_l] = sign / wp[ext]
            c = np.linalg.solve(a, dp[ext])[:big_l]
            worst = 0.0
            for s in range(0, g, 1024):
                p = np.cos(2 * np.pi * np.outer(nu[s : s + 1024], k)) @ c
                worst = max(worst, float(np.max(np.abs(wp[s : s + 1024] * (dp[s : s + 1024] - p)))))
            if worst > abs(delta) * (1 + 1e-3) + 100 * slack:
                break
            if anti:
                return _antisymmetric_taps(c, odd), nu[ext]
            if odd:
                return np.concatenate((c[:0:-1] / 2, c[:1], c[1:] / 2)), nu[ext]
            beta = np.empty(big_l)
            beta[0] = c[0] + (c[1] / 2 if big_l > 1 else 0.0)
            if big_l > 1:
                beta[1:-1] = (c[1:-1] + c[2:]) / 2
                beta[-1] = c[-1] / 2
            return np.concatenate((beta[::-1] / 2, beta / 2)), nu[ext]
        ext = np.array(new)
    return None


def _taps(taps: ArrayLike) -> NDArray[np.float64]:
    h = np.asarray(taps)
    if h.ndim != 1 or h.size == 0 or np.iscomplexobj(h):
        raise ValueError("taps must be a non-empty 1-D real array")
    h = np.array(real_values(h, "taps"), dtype=np.float64)  # a copy: callers may change theirs
    if not np.all(np.isfinite(h)):
        raise ValueError("taps must be finite")
    return h


def fir_least_squares(
    num_taps: int,
    bands: ArrayLike,
    desired: ArrayLike,
    sample_rate: float,
    weights: ArrayLike | None = None,
    kind: str = "filter",
) -> NDArray[np.float64]:
    """Symmetric (``kind="filter"``) or antisymmetric (``"hilbert"``, ``"differentiator"``) taps
    minimizing the weighted integral squared error over ``bands`` (edge pairs in Hz), the desired
    gain linear across each band from its two ``desired`` edge values (conventions: FIR filters,
    Least-squares design)."""
    n = count(num_taps, "num_taps")
    if kind not in ("filter", "hilbert", "differentiator"):
        raise ValueError("kind must be 'filter', 'hilbert' or 'differentiator'")
    if kind != "filter":
        if not 2 <= n <= 1001:
            raise ValueError("num_taps must be in [2, 1001] for an antisymmetric kind")
    elif not 1 <= n <= 1001:
        raise ValueError("num_taps must be in [1, 1001]")
    fs = _rate(sample_rate)
    b = reals(bands, "bands")
    if b.ndim != 1 or b.size < 2 or b.size % 2 or not np.all(np.isfinite(b)):
        raise ValueError("bands must be a finite 1-D array of edge pairs")
    if b[0] < 0 or b[-1] > fs / 2 or np.any(np.diff(b) <= 0):
        raise ValueError("band edges must increase strictly from >= 0 to <= sample_rate/2")
    nb = b.size // 2
    d = reals(desired, "desired")
    if d.shape != (2 * nb,) or not np.all(np.isfinite(d)):
        raise ValueError("desired must have two finite values per band (its edge gains)")
    w = np.ones(nb) if weights is None else reals(weights, "weights")
    if w.shape != (nb,) or not np.all(np.isfinite(w)) or np.any(w <= 0):
        raise ValueError("weights must have one positive finite value per band")
    if kind != "filter":
        return _least_squares_antisymmetric(n, b, d, fs, w, kind == "differentiator")
    odd = n % 2 == 1
    big_l = (n + 1) // 2 if odd else n // 2
    t = np.arange(big_l, dtype=np.float64) + (0.0 if odd else 0.5)
    diff = t[:, None] - t[None, :]
    summ = t[:, None] + t[None, :]
    g = np.zeros((big_l, big_l))
    p = np.zeros(big_l)
    for j in range(nb):
        lo, hi = b[2 * j] / fs, b[2 * j + 1] / fs
        slope = (d[2 * j + 1] - d[2 * j]) / (hi - lo)
        g += w[j] * (_cos_integral(diff, lo, hi) + _cos_integral(summ, lo, hi)) / 2
        level = d[2 * j] - slope * lo  # D(nu) = level + slope * nu
        p += w[j] * (level * _cos_integral(t, lo, hi) + slope * _nu_cos_integral(t, lo, hi))
    a = np.linalg.solve(g, p)
    h = np.zeros(n)
    if odd:
        c = (n - 1) // 2
        h[c] = a[0]
        h[c + 1 :] = a[1:] / 2
        h[:c] = a[:0:-1] / 2
    else:
        h[n // 2 :] = a / 2
        h[: n // 2] = a[::-1] / 2
    return h


def _least_squares_antisymmetric(
    n: int,
    b: NDArray[np.float64],
    d: NDArray[np.float64],
    fs: float,
    w: NDArray[np.float64],
    differentiator: bool,
) -> NDArray[np.float64]:
    """The sine-basis normal equations of the antisymmetric kinds (conventions)."""
    big_l = n // 2
    t = np.arange(big_l, dtype=np.float64) + (1.0 if n % 2 == 1 else 0.5)
    diff = t[:, None] - t[None, :]
    summ = t[:, None] + t[None, :]
    g = np.zeros((big_l, big_l))
    p = np.zeros(big_l)
    for j in range(b.size // 2):
        lo, hi = b[2 * j] / fs, b[2 * j + 1] / fs
        slope = (d[2 * j + 1] - d[2 * j]) / (hi - lo)
        level = d[2 * j] - slope * lo
        g += w[j] * (_cos_integral(diff, lo, hi) - _cos_integral(summ, lo, hi)) / 2
        m0, m1, m2 = (_sin_moment(i, t, lo, hi) for i in range(3))
        if differentiator:
            p += w[j] * -2 * np.pi * (level * m1 + slope * m2)
        else:
            p += w[j] * (level * m0 + slope * m1)
    a = np.linalg.solve(g, p)
    h = np.zeros(n)
    h[n // 2 + n % 2 :] = a / 2  # the taps after the centre; an odd N's centre stays 0
    h[: n // 2] = -a[::-1] / 2
    return h


def _sin_moment(i: int, u: NDArray[np.float64], lo: float, hi: float) -> NDArray[np.float64]:
    """``M_i(u)``: the integral of ``nu**i sin(2 pi u nu)`` over ``[lo, hi]``, ``u != 0``."""
    k = 2 * np.pi * u

    def f(v: float) -> NDArray[np.float64]:
        cs, sn = np.cos(k * v), np.sin(k * v)
        if i == 0:
            return np.asarray(-cs / k, dtype=np.float64)
        if i == 1:
            return np.asarray(-v * cs / k + sn / k**2, dtype=np.float64)
        return np.asarray(-v * v * cs / k + 2 * v * sn / k**2 + 2 * cs / k**3, dtype=np.float64)

    return np.asarray(f(hi) - f(lo), dtype=np.float64)


def _cos_integral(u: NDArray[np.float64], lo: float, hi: float) -> NDArray[np.float64]:
    """``C(u)``: the integral of ``cos(2 pi u nu)`` over ``[lo, hi]`` (conventions)."""
    k = 2 * np.pi * np.where(u == 0, 1.0, u)
    out = (np.sin(k * hi) - np.sin(k * lo)) / k
    return np.asarray(np.where(u == 0, hi - lo, out), dtype=np.float64)


def _nu_cos_integral(u: NDArray[np.float64], lo: float, hi: float) -> NDArray[np.float64]:
    """``S(u)``: the integral of ``nu cos(2 pi u nu)`` over ``[lo, hi]`` (conventions)."""
    k = 2 * np.pi * np.where(u == 0, 1.0, u)

    def f(v: float) -> NDArray[np.float64]:
        return np.asarray(v * np.sin(k * v) / k + np.cos(k * v) / k**2, dtype=np.float64)

    return np.asarray(np.where(u == 0, (hi * hi - lo * lo) / 2, f(hi) - f(lo)), dtype=np.float64)


def fir_frequency_sampling(
    num_taps: int,
    frequencies: ArrayLike,
    gains: ArrayLike,
    sample_rate: float,
    window: str = "hamming",
    beta: float | None = None,
    num_points: int | None = None,
    kind: str = "filter",
) -> NDArray[np.float64]:
    """Symmetric (``kind="filter"``) or antisymmetric (``"hilbert"``, ``"differentiator"``) taps
    from the piecewise-linear gain through ``(frequencies, gains)`` sampled on
    ``num_points`` points from 0 to ``sample_rate/2``, inverse DFT with linear phase, then the
    symmetric window (conventions: FIR filters, Frequency-sampling design)."""
    n = count(num_taps, "num_taps")
    if n < 1:
        raise ValueError("num_taps must be at least 1")
    fs = _rate(sample_rate)
    f = reals(frequencies, "frequencies")
    if f.ndim != 1 or f.size < 2 or not np.all(np.isfinite(f)):
        raise ValueError("frequencies must be a finite 1-D array of at least two values")
    if f[0] != 0 or f[-1] != fs / 2 or np.any(np.diff(f) <= 0):
        raise ValueError("frequencies must increase strictly from 0 to sample_rate/2")
    g = reals(gains, "gains")
    if g.shape != f.shape or not np.all(np.isfinite(g)):
        raise ValueError("gains must have one finite value per frequency")
    if kind not in ("filter", "hilbert", "differentiator"):
        raise ValueError("kind must be 'filter', 'hilbert' or 'differentiator'")
    anti = kind != "filter"
    if anti and n < 2:
        raise ValueError("an antisymmetric kind needs num_taps >= 2")
    if not anti and n % 2 == 0 and g[-1] != 0:
        raise ValueError("an even num_taps needs zero gain at sample_rate/2")
    if anti and n % 2 == 1 and g[-1] != 0:
        raise ValueError("an odd antisymmetric design needs zero gain at sample_rate/2")
    if kind == "hilbert" and g[0] != 0:
        raise ValueError("a Hilbert design needs zero gain at 0")
    if num_points is None:
        k = 1 << (max(n, 512) - 1).bit_length()
        k += 1
    else:
        k = count(num_points, "num_points")
        if not 2 <= k <= (1 << 20) + 1:
            raise ValueError("num_points must be in [2, 2**20 + 1]")
    big_l = 2 * (k - 1)
    if big_l < n:
        raise ValueError("2*(num_points - 1) must be at least num_taps")
    w = _window(window, n, symmetric=True, beta=beta)
    nu = np.arange(k, dtype=np.float64) / big_l
    nb = f / fs
    i = np.clip(np.searchsorted(nb, nu, side="left") - 1, 0, nb.size - 2)
    grid = g[i] + (g[i + 1] - g[i]) * (nu - nb[i]) / (nb[i + 1] - nb[i])
    if kind == "differentiator":
        grid = -2 * np.pi * nu * grid
    phase = np.exp(-1j * np.pi * np.arange(k) * (n - 1) / big_l) * (-1j if anti else 1)
    h = np.fft.irfft(grid * phase, big_l)[:n] * w
    return np.asarray((h - h[::-1] if anti else h + h[::-1]) / 2, dtype=np.float64)


def fir_response(
    taps: ArrayLike, frequencies: ArrayLike, sample_rate: float
) -> NDArray[np.complex128]:
    """Complex response ``H(f) = sum h[n] exp(-j 2 pi f n / fs)`` at each frequency."""
    h = _taps(taps)
    fs = _rate(sample_rate)
    f = reals(frequencies, "frequencies")
    if f.ndim != 1 or not np.all(np.isfinite(f)):
        raise ValueError("frequencies must be a finite 1-D array")
    n = np.arange(h.size, dtype=np.float64)
    # the exact remainder first (ADR 0666): f/fs and (f/fs) n can overflow
    nu = np.fmod(f, fs) / fs
    return np.asarray(np.exp(-2j * np.pi * np.outer(nu, n)) @ h, dtype=np.complex128)


def fir_group_delay(
    taps: ArrayLike, frequencies: ArrayLike, sample_rate: float
) -> NDArray[np.float64]:
    """Group delay ``-d(phase)/d(omega)`` in samples at each frequency, in closed form; NaN where
    the response is within rounding of 0 (conventions: FIR filters, Group delay)."""
    h = _taps(taps)
    fs = _rate(sample_rate)
    f = reals(frequencies, "frequencies")
    if f.ndim != 1 or not np.all(np.isfinite(f)):
        raise ValueError("frequencies must be a finite 1-D array")
    return _poly_delay(h, np.fmod(f, fs) / fs)  # the exact remainder first (ADR 0666)


def _poly_delay(c: NDArray[np.float64], nu: NDArray[np.float64]) -> NDArray[np.float64]:
    """``Re(R/P)`` for ``P = sum c_n e^(-j 2 pi nu n)``, ``R = sum n c_n e^(-j 2 pi nu n)``; NaN
    where ``|P| <= 1e-10 sum |c_n|``."""
    n = np.arange(c.size, dtype=np.float64)
    e = np.exp(-2j * np.pi * np.outer(nu, n))
    with np.errstate(over="ignore", invalid="ignore"):  # past the doubles: again below
        p = e @ c
        r = e @ (n * c)
        size = np.full(nu.size, np.sum(np.abs(c)))
    # below 2^-968 a P that is not small can be subnormal, and NumPy's R/P takes 1/P (ADR 0888)
    bad = ~(np.isfinite(p) & np.isfinite(r) & np.isfinite(size) & (size >= 2.0**-968))
    if bad.any():  # the same sums of c times 2^-m, 2^m above every |c_n|, exact (ADR 0883)
        c = np.ldexp(c, -np.frexp(np.max(np.abs(c)))[1])
        p[bad] = e[bad] @ c
        r[bad] = e[bad] @ (n * c)
        size[bad] = np.sum(np.abs(c))
    small = np.abs(p) <= 1e-10 * size
    tau = np.real(r / np.where(small, 1.0, p))
    return np.asarray(np.where(small, np.nan, tau), dtype=np.float64)


class FirFilter:
    """Causal direct-form FIR filter that keeps its state across chunks (conventions: FIR filters).

    The first non-empty chunk fixes the filter as real or complex until :meth:`reset`.
    """

    def __init__(self, taps: ArrayLike) -> None:
        self._h = _taps(taps)
        self._complex: bool | None = None
        self._state: NDArray[np.complex128] | NDArray[np.float64] = np.zeros(0)

    @property
    def taps(self) -> NDArray[np.float64]:
        """A copy of the taps."""
        return self._h.copy()

    def reset(self) -> None:
        """Forget every sample seen, as if new."""
        self._complex = None
        self._state = np.zeros(0)

    def process(self, chunk: ArrayLike) -> NDArray[np.complex128] | NDArray[np.float64]:
        """The next ``len(chunk)`` output samples."""
        a = np.asarray(chunk)
        if a.ndim != 1:
            raise ValueError("chunk must be a 1-D array")
        a = sample_values(a, "chunk")
        is_complex = bool(np.iscomplexobj(a))
        x = np.asarray(a, dtype=np.complex128 if is_complex else np.float64)
        if x.size == 0:
            empty = np.zeros(0, dtype=np.complex128 if self._complex else np.float64)
            return cast("NDArray[np.complex128] | NDArray[np.float64]", empty)
        if self._complex is None:
            self._complex = is_complex
            self._state = cast(
                "NDArray[np.complex128] | NDArray[np.float64]",
                np.zeros(self._h.size - 1, dtype=x.dtype),
            )
        elif self._complex != is_complex:
            kind = "complex" if self._complex else "real"
            raise ValueError(f"this filter takes {kind} samples until reset()")
        ext = np.concatenate([self._state, x])
        y = np.convolve(ext, self._h, mode="valid")
        self._state = ext[ext.size - (self._h.size - 1) :]
        return cast("NDArray[np.complex128] | NDArray[np.float64]", y)


def _sos(sos: ArrayLike) -> NDArray[np.float64]:
    """A copy of a cascade of second-order sections, each row divided by its ``a0``."""
    s = np.asarray(sos)
    if s.ndim != 2 or s.shape[0] == 0 or s.shape[1] != 6 or np.iscomplexobj(s):
        raise ValueError(
            "sos must be a real array of shape (sections, 6) with at least one section"
        )
    s = np.array(real_values(s, "sos"), dtype=np.float64)
    if not np.all(np.isfinite(s)):
        raise ValueError("sos must be finite")
    if np.any(s[:, 3] == 0):
        raise ValueError("every section needs a0 != 0")
    return np.asarray(s / s[:, 3:4], dtype=np.float64)


def _order(order: int) -> int:
    n = count(order, "order")
    if not 1 <= n <= 1000:
        raise ValueError("order must be between 1 and 1000")
    return n


def _usable(rows: list[list[float]]) -> NDArray[np.float64]:
    """The design's sections, if each is finite and strictly stable; a cutoff (or band edge) too
    near 0 or fs/2 rounds to a pole on the unit circle and is rejected."""
    for row in rows:
        a1, a2 = row[4], row[5]
        if not (all(math.isfinite(v) for v in row) and abs(a2) < 1 and abs(a1) < 1 + a2):
            raise ValueError(
                "the design rounds to a pole on or outside the unit circle: the cutoff is too "
                "close to 0 or sample_rate/2 (or the dB value too small) for double precision"
            )
    return np.array(rows, dtype=np.float64)


def _db_power_ratio(x: float, name: str) -> float:
    """``10^(x/10) - 1`` for ``0 < x <= 200`` dB, without losing digits for small ``x``."""
    v = real(x, name)
    if not 0 < v <= 200:
        raise ValueError(f"{name} must be in (0, 200] dB")
    eps2 = math.expm1(v * math.log(10) / 10)
    if eps2 == 0:
        raise ValueError(f"{name} is too small for double precision: 10^(x/10) - 1 rounds to 0")
    return eps2


def _theta(i: int, n: int) -> float:
    return math.pi / 2 + math.pi * (2 * i + 1) / (2 * n)


def _butterworth(order: int, cutoff: float, sample_rate: float, high: bool) -> NDArray[np.float64]:
    n = _order(order)
    return _cascade(n, cutoff, sample_rate, high, lambda i: cmath.exp(1j * _theta(i, n)))


def _bessel_theta(n: int, s: complex) -> tuple[complex, complex]:
    """The reverse Bessel polynomial and its derivative at ``s``, by the recurrence."""
    t0, t1, d0, d1 = 1 + 0j, s + 1, 0j, 1 + 0j
    for k in range(2, n + 1):
        t0, t1, d0, d1 = (
            t1,
            (2 * k - 1) * t1 + s * s * t0,
            d1,
            (2 * k - 1) * d1 + 2 * s * t0 + s * s * d0,
        )
    return t1, d1


def _bessel_prototype(n: int) -> list[complex]:
    """The Bessel prototype's poles normalized to -3 dB at 1 (conventions: Bessel design): pair
    ``i``'s upper pole for ``i < n // 2``, from the highest Q, then the real pole for an odd
    ``n``."""
    a0 = math.factorial(2 * n) / (2**n * math.factorial(n))
    r = a0 ** (1 / n)  # the roots' geometric mean; Aberth starts on Butterworth's angles
    z = [r * cmath.exp(1j * _theta(i, n)) for i in range(n)]
    for _ in range(100):
        steps = []
        for i, zi in enumerate(z):
            t, dt = _bessel_theta(n, zi)
            w = t / dt
            steps.append(w / (1 - w * sum(1 / (zi - zj) for j, zj in enumerate(z) if j != i)))
        z = [zi - st for zi, st in zip(z, steps, strict=True)]
        if max(abs(st) / abs(zi) for zi, st in zip(z, steps, strict=True)) <= 1e-15:
            break
    z = [zi - _bessel_theta(n, zi)[0] / _bessel_theta(n, zi)[1] for zi in z]  # a Newton step
    lo, hi = 0.0, 1.0  # omega_0: |theta(j w)|^2 = 2 theta(0)^2, increasing in w
    while abs(_bessel_theta(n, 1j * hi)[0]) ** 2 < 2 * a0 * a0:
        hi *= 2
    while lo < (mid := (lo + hi) / 2) < hi:
        if abs(_bessel_theta(n, 1j * mid)[0]) ** 2 < 2 * a0 * a0:
            lo = mid
        else:
            hi = mid
    w0 = (lo + hi) / 2
    real = [p for p in z if abs(p.imag) <= 1e-12 * abs(p)]  # the real pole: zero to rounding
    pairs = sorted((p for p in z if p.imag > 1e-12 * abs(p)), key=lambda p: -p.imag / -p.real)
    return [p / w0 for p in pairs] + [complex(p.real / w0, 0) for p in real]


def _bessel_poles(order: int) -> list[complex]:
    n = count(order, "order")
    if not 1 <= n <= 10:
        raise ValueError("order must be between 1 and 10: higher Bessel poles are lost to rounding")
    return _bessel_prototype(n)


def _bessel(order: int, cutoff: float, sample_rate: float, high: bool) -> NDArray[np.float64]:
    poles = _bessel_poles(order)
    return _cascade(int(order), cutoff, sample_rate, high, lambda i: poles[i])


def _bessel_band(
    order: int, low: float, high: float, sample_rate: float, stop: bool
) -> NDArray[np.float64]:
    poles = _bessel_poles(order)
    return _band(int(order), low, high, sample_rate, stop, lambda i: poles[i])


def _chebyshev1(
    order: int, ripple_db: float, cutoff: float, sample_rate: float, high: bool
) -> NDArray[np.float64]:
    n = _order(order)
    eps2 = _db_power_ratio(ripple_db, "ripple_db")
    r = float(ripple_db)
    mu = math.asinh(1 / math.sqrt(eps2)) / n
    sh, ch = math.sinh(mu), math.cosh(mu)
    rows = _cascade(
        n,
        cutoff,
        sample_rate,
        high,
        lambda i: complex(sh * math.cos(_theta(i, n)), ch * math.sin(_theta(i, n))),
    )
    if n % 2 == 0:
        rows[0, :3] *= 10 ** (-r / 20)  # the ripple's low point at DC (or fs/2)
    return rows


def _chebyshev2(
    order: int, attenuation_db: float, cutoff: float, sample_rate: float, high: bool
) -> NDArray[np.float64]:
    n = _order(order)
    mu = math.asinh(math.sqrt(_db_power_ratio(attenuation_db, "attenuation_db"))) / n
    sh, ch = math.sinh(mu), math.cosh(mu)
    return _cascade(
        n,
        cutoff,
        sample_rate,
        high,
        lambda i: 1 / complex(sh * math.cos(_theta(i, n)), ch * math.sin(_theta(i, n))),
        lambda i: 1 / math.sin(_theta(i, n)),
    )


def _landen(m: float, mp: float) -> list[float]:
    """Descending Landen moduli ``m_1, m_2, ...`` of ``m`` (complement ``mp`` given separately)."""
    out = []
    while m > 1e-12:
        m, mp = (m / (1 + mp)) ** 2, 2 * math.sqrt(mp) / (1 + mp)
        out.append(m)
    return out


def _ellip_k(m: float, mp: float) -> float:
    """Complete elliptic integral of the first kind ``K(m)``."""
    return math.pi / 2 * math.prod(1 + v for v in _landen(m, mp))


def _cd(u: complex, ladder: list[float]) -> complex:
    """Jacobi ``cd(u K, m)`` from ``m``'s Landen ladder."""
    w = cmath.cos(u * math.pi / 2)
    for v in reversed(ladder):
        w = (1 + v) * w / (1 + v * w * w)
    return w


def _selectivity(n: int, k1: float, k1p: float) -> tuple[float, float]:
    """``k`` and ``k'`` from the degree equation ``K'(k)/K(k) = K'(k1)/(n K(k1))``."""
    tau = _ellip_k(k1p, k1) / (n * _ellip_k(k1, k1p))

    def product(q: float) -> float:
        p, m = 4 * math.sqrt(q), 1
        while q ** (2 * m - 1) > 1e-18:
            p *= ((1 + q ** (2 * m)) / (1 + q ** (2 * m - 1))) ** 4
            m += 1
        return p

    if tau >= 1:
        k = product(math.exp(-math.pi * tau))
        return k, math.sqrt((1 - k) * (1 + k))
    kp = product(math.exp(-math.pi / tau))
    return math.sqrt((1 - kp) * (1 + kp)), kp


def _elliptic_prototype(
    n: int, ripple_db: float, attenuation_db: float
) -> tuple[Callable[[int], complex], Callable[[int], float]]:
    """The elliptic prototype's pole ``i`` and pair ``i``'s zero frequency (edge 1)."""
    ep = math.sqrt(_db_power_ratio(ripple_db, "ripple_db"))
    es = math.sqrt(_db_power_ratio(attenuation_db, "attenuation_db"))
    if not float(ripple_db) < float(attenuation_db):
        raise ValueError("ripple_db must be less than attenuation_db")
    k1 = ep / es
    k1p = math.sqrt((1 - k1) * (1 + k1))
    if k1p == 0:  # K(k1) is infinite, so tau and k' are 0 (and the Landen ladder never ends)
        raise ValueError(
            "the transition band is too narrow for double precision (k' < 1e-6): ripple_db "
            "and attenuation_db round to the same epsilon"
        )
    k, kp = _selectivity(n, k1, k1p)
    if not kp >= 1e-6:  # the stop band would start within k'^2/2 (5e-13) of the cutoff
        raise ValueError(
            "the transition band is too narrow for double precision (k' < 1e-6): the order is "
            "too high for ripple_db and attenuation_db"
        )
    y, prev = 1 / ep, k1
    for v in _landen(k1, k1p):
        y = 2 * y / ((1 + v) * (1 + math.sqrt(1 + prev * prev * y * y)))
        prev = v
    v0 = 2 / math.pi * math.asinh(y) / n
    ladder = _landen(k, kp)
    return (
        lambda i: 1j * _cd((2 * i + 1) / n - 1j * v0, ladder),
        lambda i: 1 / (k * _cd((2 * i + 1) / n, ladder).real),
    )


def _elliptic(
    order: int,
    ripple_db: float,
    attenuation_db: float,
    cutoff: float,
    sample_rate: float,
    high: bool,
) -> NDArray[np.float64]:
    n = _order(order)
    poles, zeros = _elliptic_prototype(n, ripple_db, attenuation_db)
    rows = _cascade(n, cutoff, sample_rate, high, poles, zeros)
    if n % 2 == 0:
        rows[0, :3] *= 10 ** (-float(ripple_db) / 20)  # the ripple's low point at DC (or fs/2)
    return rows


def _cascade(
    n: int,
    cutoff: float,
    sample_rate: float,
    high: bool,
    prototype: Callable[[int], complex],
    zeros: Callable[[int], float] | None = None,
) -> NDArray[np.float64]:
    """Sections from the analog prototype poles (cutoff 1) and, for pair ``i``, zeros at
    ``s = ±j·zeros(i)`` (default: Butterworth's, at infinity): low-pass or high-pass, prewarped
    bilinear transform, Butterworth section order and unit gain at DC or fs/2."""
    fs = _rate(sample_rate)
    k = math.tan(math.pi * _band_edge(cutoff, fs, "cutoff"))
    zero = 1.0 if high else -1.0  # zeros at z = 1 (high-pass) or z = -1 (low-pass)
    rows: list[list[float]] = []

    def pole(i: int) -> complex:
        """Prototype pole ``i`` scaled to the prewarped cutoff, through the bilinear transform."""
        s = k / prototype(i) if high else k * prototype(i)
        return (1 + s) / (1 - s)

    if n % 2:
        p = pole((n - 1) // 2).real
        g = (1 + p) / 2 if high else (1 - p) / 2  # unit gain at fs/2 or DC
        rows.append([g, -zero * g, 0.0, 1.0, -p, 0.0])
    for i in range(n // 2 - 1, -1, -1):
        z = pole(i)
        a1, a2 = -2 * z.real, abs(z) ** 2
        c, ref = zero, 4.0  # numerator 1 - 2c z^-1 + z^-2: a double zero at z = zero, or a pair
        if zeros is not None:  # on the circle; ref = 2 + 2 zero c, its value at z = -zero, exactly
            w = k / zeros(i) if high else k * zeros(i)
            c = (1 - w * w) / (1 + w * w)
            ref = 4 / (1 + w * w) if high else 4 * w * w / (1 + w * w)
        # unit gain at the reference z = -zero; ref is 0 only when w*w underflows or overflows,
        # where the poles round to z = 1 or -1, and the non-finite gain lets _usable reject it
        g = (1 - zero * a1 + a2) / ref if ref != 0 else math.nan
        rows.append([g, -2 * c * g, g, 1.0, a1, a2])
    return _usable(rows)


def butterworth_lowpass(order: int, cutoff: float, sample_rate: float) -> NDArray[np.float64]:
    """Butterworth low-pass by the bilinear transform, as second-order sections (conventions: IIR
    filters)."""
    return _butterworth(order, cutoff, sample_rate, high=False)


def butterworth_highpass(order: int, cutoff: float, sample_rate: float) -> NDArray[np.float64]:
    """Butterworth high-pass by the bilinear transform, as second-order sections (conventions: IIR
    filters)."""
    return _butterworth(order, cutoff, sample_rate, high=True)


@dataclass(frozen=True, eq=False)
class Crossover:
    """The low and high bands of a crossover, each a cascade of second-order sections
    (conventions: Linkwitz-Riley crossover; ADR 0284)."""

    low: NDArray[np.float64]
    high: NDArray[np.float64]


def linkwitz_riley(order: int, cutoff: float, sample_rate: float) -> Crossover:
    """Linkwitz-Riley crossover of even ``order``: each band a squared Butterworth of half the
    order, the two summing to an all-pass (conventions: Linkwitz-Riley crossover; ADR 0284)."""
    n = count(order, "order")
    if n < 2 or n > 2000 or n % 2:
        raise ValueError("order must be even, from 2 to 2000")
    lo = butterworth_lowpass(n // 2, cutoff, sample_rate)
    hi = butterworth_highpass(n // 2, cutoff, sample_rate)
    high = np.vstack([hi, hi])
    if (n // 2) % 2:
        high[0, :3] = -high[0, :3]
    return Crossover(np.vstack([lo, lo]), high)


@dataclass(frozen=True, eq=False)
class Bands:
    """The low and high bands of a split signal (conventions: Two-band splitter; ADR 0285)."""

    low: NDArray[np.float64]
    high: NDArray[np.float64]


def crossover_split(samples: ArrayLike, order: int, cutoff: float, sample_rate: float) -> Bands:
    """Split real samples into the low and high bands of a Linkwitz-Riley crossover, each run from
    rest (conventions: Two-band splitter; ADR 0285)."""
    lr = linkwitz_riley(order, cutoff, sample_rate)
    x = _mono(samples)
    low = np.asarray(IirFilter(lr.low).process(x), dtype=np.float64)
    high = np.asarray(IirFilter(lr.high).process(x), dtype=np.float64)
    return Bands(low, high)


@dataclass(frozen=True, eq=False)
class Dwt:
    """The approximation and detail coefficients of one level of a discrete wavelet transform
    (conventions: Discrete wavelet transform; ADR 0736)."""

    approximation: NDArray[np.float64]
    detail: NDArray[np.float64]


# Daubechies 3 to 10: the nearest doubles of the taps from the spectral factorization of
# cos^2N(w/2) P(sin^2(w/2)), its zeros inside the unit circle, at 80 digits (ADR 0756)
_DAUBECHIES: dict[str, tuple[float, ...]] = {
    "db3": (
        0.33267055295008263,
        0.8068915093110925,
        0.45987750211849154,
        -0.13501102001025458,
        -0.08544127388202666,
        0.03522629188570953,
    ),
    "db4": (
        0.2303778133088965,
        0.7148465705529157,
        0.6308807679298589,
        -0.027983769416859854,
        -0.18703481171909309,
        0.030841381835560764,
        0.0328830116668852,
        -0.010597401785069032,
    ),
    "db5": (
        0.16010239797419293,
        0.6038292697971896,
        0.7243085284377729,
        0.13842814590132074,
        -0.24229488706638203,
        -0.032244869584638375,
        0.07757149384004572,
        -0.006241490212798274,
        -0.012580751999081999,
        0.0033357252854737712,
    ),
    "db6": (
        0.11154074335010947,
        0.49462389039845306,
        0.7511339080210954,
        0.31525035170919763,
        -0.22626469396543983,
        -0.12976686756726194,
        0.09750160558732304,
        0.027522865530305727,
        -0.03158203931748603,
        0.0005538422011614961,
        0.004777257510945511,
        -0.0010773010853084796,
    ),
    "db7": (
        0.07785205408500918,
        0.3965393194819173,
        0.7291320908462351,
        0.4697822874051931,
        -0.14390600392856498,
        -0.22403618499387498,
        0.07130921926683026,
        0.08061260915108308,
        -0.03802993693501441,
        -0.01657454163066688,
        0.01255099855609984,
        0.0004295779729213665,
        -0.0018016407040474908,
        0.00035371379997452024,
    ),
    "db8": (
        0.05441584224310401,
        0.31287159091429995,
        0.6756307362972898,
        0.5853546836542067,
        -0.015829105256349306,
        -0.2840155429615469,
        0.0004724845739132828,
        0.12874742662047847,
        -0.017369301001807547,
        -0.044088253930794755,
        0.013981027917398282,
        0.008746094047405777,
        -0.004870352993451574,
        -0.00039174037337694705,
        0.0006754494064505693,
        -0.00011747678412476953,
    ),
    "db9": (
        0.038077947363878345,
        0.24383467461259034,
        0.6048231236901112,
        0.6572880780513005,
        0.13319738582500756,
        -0.2932737832791749,
        -0.09684078322297646,
        0.14854074933810638,
        0.03072568147933338,
        -0.06763282906132997,
        0.00025094711483145197,
        0.022361662123679096,
        -0.004723204757751397,
        -0.00428150368246343,
        0.0018476468830562265,
        0.00023038576352319597,
        -0.0002519631889427101,
        3.93473203162716e-05,
    ),
    "db10": (
        0.026670057900555554,
        0.1881768000776915,
        0.5272011889317256,
        0.6884590394536035,
        0.2811723436605775,
        -0.24984642432731538,
        -0.19594627437737705,
        0.12736934033579325,
        0.09305736460357235,
        -0.07139414716639708,
        -0.029457536821875813,
        0.033212674059341,
        0.0036065535669561697,
        -0.010733175483330575,
        0.001395351747052901,
        0.001992405295185056,
        -0.0006858566949597116,
        -0.00011646685512928545,
        9.358867032006959e-05,
        -1.3264202894521244e-05,
    ),
}


def _wavelet_filters(wavelet: str) -> tuple[list[float], list[float]]:
    # the orthonormal scaling filter h and the wavelet filter g_j = (-1)^j h_{L-1-j}
    if not isinstance(wavelet, str):
        raise ValueError("wavelet must be a name")
    s2 = math.sqrt(2.0)
    if wavelet == "haar":
        h = [1 / s2, 1 / s2]
    elif wavelet == "db2":
        s3 = math.sqrt(3.0)
        h = [(1 + s3) / (4 * s2), (3 + s3) / (4 * s2), (3 - s3) / (4 * s2), (1 - s3) / (4 * s2)]
    elif wavelet in _DAUBECHIES:
        h = list(_DAUBECHIES[wavelet])
    else:
        raise ValueError("wavelet must be 'haar' or 'db2' to 'db10'")
    g = [h[-1 - j] if j % 2 == 0 else -h[-1 - j] for j in range(len(h))]
    return h, g


def _wavelet_exponent(*arrays: NDArray[np.float64]) -> int:
    # the power of 2 to scale by: up to a largest magnitude in [1, 2) below 1, exact; down by 1
    # from 2^1023, so a partial sum past the doubles has taps of sum |h| > 2 behind it and the
    # rest, below sum |h| - 2 < 1 times the top, cannot bring the result back (sum |h| at most
    # 2.53, Daubechies 10); else 0, so no sample loses digits to a large one (ADRs 0740, 0756)
    top = max(float(np.max(np.abs(a))) for a in arrays)
    e = math.frexp(top)[1] - 1 if top > 0 else 0
    return min(e, 0) + max(e - 1022, 0)


def dwt(samples: ArrayLike, wavelet: str) -> Dwt:
    """One level of the orthonormal discrete wavelet transform, extended periodically:
    ``a_k = sum h_j x[(2k + j) mod N]`` and ``d_k = sum g_j x[(2k + j) mod N]`` (conventions:
    Discrete wavelet transform; ADR 0736)."""
    h, g = _wavelet_filters(wavelet)
    x = _mono(samples)
    n = x.size
    if n % 2:
        raise ValueError("samples must have an even length")
    e = _wavelet_exponent(x)
    xs = np.ldexp(x, -e)  # so a partial sum overflows only where the result does
    k2 = 2 * np.arange(n // 2)
    a = np.zeros(n // 2)
    d = np.zeros(n // 2)
    with np.errstate(over="ignore"):  # +-inf past the doubles, without a warning (ADR 0766)
        for j in range(len(h)):
            v = xs[(k2 + j) % n]
            a = a + h[j] * v
            d = d + g[j] * v
        return Dwt(np.ldexp(a, e), np.ldexp(d, e))


def _coefficients(values: ArrayLike, what: str) -> NDArray[np.float64]:
    c = _vector(values, what)
    if np.iscomplexobj(c):
        raise ValueError(f"{what} must be real")
    if not np.all(np.isfinite(c)):
        raise ValueError(f"{what} must be finite")
    return np.asarray(c, dtype=np.float64)


def idwt(approximation: ArrayLike, detail: ArrayLike, wavelet: str) -> NDArray[np.float64]:
    """The samples whose ``dwt`` is ``(approximation, detail)``, the transform's transpose:
    ``x[(2k + j) mod N] += h_j a_k + g_j d_k`` (conventions: Discrete wavelet transform;
    ADR 0736)."""
    h, g = _wavelet_filters(wavelet)
    a = _coefficients(approximation, "approximation")
    d = _coefficients(detail, "detail")
    if a.size != d.size:
        raise ValueError("approximation and detail must have the same length")
    n = 2 * a.size
    e = _wavelet_exponent(a, d)
    a = np.ldexp(a, -e)
    d = np.ldexp(d, -e)
    k2 = 2 * np.arange(a.size)
    y = np.zeros(n)
    for j in range(len(h)):
        i = (k2 + j) % n  # distinct for one j, so each sample takes one term per j
        y[i] = y[i] + (h[j] * a + g[j] * d)
    with np.errstate(over="ignore"):  # +-inf past the doubles, without a warning (ADR 0766)
        return np.ldexp(y, e)


def _past_the_doubles(values: NDArray[np.float64]) -> None:
    if not np.all(np.isfinite(values)):
        raise ValueError("an approximation before the last level is past the doubles")


def _multilevel_exponent(*arrays: NDArray[np.float64]) -> int:
    # the power of 2 that brings a largest magnitude below 1 up to [1, 2), so no level between
    # rounds to the subnormals; exact both ways where nothing is subnormal (ADR 0743)
    top = max(float(np.max(np.abs(a))) for a in arrays)
    return min(math.frexp(top)[1] - 1, 0) if top > 0 else 0


def dwt_multilevel(samples: ArrayLike, wavelet: str, levels: int) -> list[NDArray[np.float64]]:
    """``levels`` levels of the discrete wavelet transform, ``[a_L, d_L, d_{L-1}, ..., d_1]``,
    coarsest first: ``(a_1, d_1) = dwt(samples)``, ``(a_l, d_l) = dwt(a_{l-1})``, on samples
    below 1 scaled by a power of 2 so no level rounds to the subnormals (conventions: Multilevel
    discrete wavelet transform; ADRs 0741 and 0743)."""
    _wavelet_filters(wavelet)
    x = _mono(samples)
    if isinstance(levels, bool | np.bool_) or not isinstance(levels, int | np.integer):
        raise ValueError("levels must be an integer")
    if levels < 1:
        raise ValueError("levels must be at least 1")
    if x.size == 0 or levels >= 63 or x.size % (1 << int(levels)):
        raise ValueError("samples must have a nonzero length divisible by 2^levels")
    s = _multilevel_exponent(x)
    a = np.ldexp(x, -s)
    details: list[NDArray[np.float64]] = []
    for level in range(int(levels)):
        if level:
            _past_the_doubles(a)
        t = dwt(a, wavelet)
        a = t.approximation
        details.insert(0, t.detail)
    return [np.ldexp(v, s) for v in [a, *details]]


def idwt_multilevel(coefficients: Sequence[ArrayLike], wavelet: str) -> NDArray[np.float64]:
    """The samples whose ``dwt_multilevel`` is ``coefficients``: from ``a = coefficients[0]``,
    ``a = idwt(a, d)`` for each later array ``d`` in turn, scaled as ``dwt_multilevel``
    (conventions: Multilevel discrete wavelet transform; ADRs 0741 and 0743)."""
    _wavelet_filters(wavelet)
    if isinstance(coefficients, str | bytes) or not isinstance(coefficients, Sequence | np.ndarray):
        raise ValueError("coefficients must be a sequence of arrays")
    c = [_coefficients(v, "coefficients") for v in coefficients]
    if len(c) < 2:
        raise ValueError("coefficients must hold at least two arrays")
    if c[0].size == 0 or c[1].size != c[0].size:
        raise ValueError("the first two coefficient arrays must have the same nonzero length")
    if any(c[i].size != 2 * c[i - 1].size for i in range(2, len(c))):
        raise ValueError("each later coefficient array must be twice as long as the one before")
    s = _multilevel_exponent(*c)
    a = np.ldexp(c[0], -s)
    for i, d in enumerate(c[1:]):
        if i:
            _past_the_doubles(a)
        a = idwt(a, np.ldexp(d, -s), wavelet)
    return np.ldexp(a, s)


@dataclass(frozen=True, eq=False)
class Dwt2:
    """One level of a two-dimensional discrete wavelet transform: low or high along axis 0
    (down the columns) then axis 1 (along the rows), approximation low-low, horizontal
    high-low, vertical low-high, diagonal high-high (conventions: Two-dimensional discrete
    wavelet transform; ADR 0760)."""

    approximation: NDArray[np.float64]
    horizontal: NDArray[np.float64]
    vertical: NDArray[np.float64]
    diagonal: NDArray[np.float64]


def _matrix_coefficients(values: ArrayLike, what: str) -> NDArray[np.float64]:
    try:
        m = np.asarray(values)
    except ValueError:
        raise ValueError(f"{what} must be a rectangular array of rows") from None
    if m.ndim != 2 or m.dtype == object:
        raise ValueError(f"{what} must be a rectangular array of rows")
    if not (np.issubdtype(m.dtype, np.number) or m.dtype == np.bool_) or np.iscomplexobj(m):
        raise ValueError(f"{what} must be real")
    m = m.astype(np.float64)
    if m.size == 0:
        raise ValueError(f"{what} must not be empty")
    if not np.all(np.isfinite(m)):
        raise ValueError(f"{what} must be finite")
    return m


def _exponent_2d(*arrays: NDArray[np.float64]) -> int:
    # the power of 2 to scale by: up to a largest magnitude in [1, 2) below 1, exact; down to
    # below 2^1021 above, so neither pass's partial sums, at most (sum |h|)^2 < 6.4 times the
    # top, leave the doubles (ADR 0760)
    top = max(float(np.max(np.abs(a))) for a in arrays)
    e = math.frexp(top)[1] - 1 if top > 0 else 0
    return min(e, 0) + max(e - 1020, 0)


def _dwt_axis(
    x: NDArray[np.float64], h: Sequence[float], g: Sequence[float]
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    # dwt's sums along axis 0, every column at once
    n = x.shape[0]
    k2 = 2 * np.arange(n // 2)
    a = np.zeros((n // 2, x.shape[1]))
    d = np.zeros((n // 2, x.shape[1]))
    for j in range(len(h)):
        v = x[(k2 + j) % n]
        a = a + h[j] * v
        d = d + g[j] * v
    return a, d


def _idwt_axis(
    a: NDArray[np.float64], d: NDArray[np.float64], h: Sequence[float], g: Sequence[float]
) -> NDArray[np.float64]:
    # idwt's sums along axis 0, every column at once
    n = 2 * a.shape[0]
    k2 = 2 * np.arange(a.shape[0])
    y = np.zeros((n, a.shape[1]))
    for j in range(len(h)):
        i = (k2 + j) % n
        y[i] = y[i] + (h[j] * a + g[j] * d)
    return y


def dwt2(samples: ArrayLike, wavelet: str) -> Dwt2:
    """One level of the two-dimensional orthonormal discrete wavelet transform, periodic and
    separable: ``dwt``'s sums along axis 1 (each row), then along axis 0 (each column), on the
    samples scaled once by a power of 2, their largest magnitude below 2^1021 and, below 1,
    into [1, 2) (conventions: Two-dimensional discrete wavelet transform; ADR 0760)."""
    h, g = _wavelet_filters(wavelet)
    x = _matrix_coefficients(samples, "samples")
    if x.shape[0] % 2 or x.shape[1] % 2:
        raise ValueError("samples must have an even number of rows and of columns")
    s = _exponent_2d(x)
    lo, hi = _dwt_axis(np.ldexp(x, -s).T, h, g)
    aa, ha = _dwt_axis(lo.T, h, g)
    av, hd = _dwt_axis(hi.T, h, g)
    with np.errstate(over="ignore"):  # +-inf past the doubles, without a warning (ADR 0766)
        return Dwt2(*(np.ldexp(v, s) for v in (aa, ha, av, hd)))


def idwt2(
    approximation: ArrayLike,
    horizontal: ArrayLike,
    vertical: ArrayLike,
    diagonal: ArrayLike,
    wavelet: str,
) -> NDArray[np.float64]:
    """The samples whose ``dwt2`` is the four arrays: ``idwt``'s sums along axis 0, then along
    axis 1, scaled as ``dwt2`` (conventions: Two-dimensional discrete wavelet transform;
    ADR 0760)."""
    h, g = _wavelet_filters(wavelet)
    c = [
        _matrix_coefficients(v, what)
        for v, what in (
            (approximation, "approximation"),
            (horizontal, "horizontal"),
            (vertical, "vertical"),
            (diagonal, "diagonal"),
        )
    ]
    if any(v.shape != c[0].shape for v in c):
        raise ValueError("the four coefficient arrays must have the same shape")
    s = _exponent_2d(*c)
    aa, ha, av, hd = (np.ldexp(v, -s) for v in c)
    lo = _idwt_axis(aa, ha, h, g)
    hi = _idwt_axis(av, hd, h, g)
    with np.errstate(over="ignore"):  # +-inf past the doubles, without a warning (ADR 0766)
        return np.ldexp(_idwt_axis(lo.T, hi.T, h, g).T, s)


@dataclass(frozen=True, eq=False)
class Dwt2Multilevel:
    """Several levels of the two-dimensional discrete wavelet transform: the coarsest
    approximation and each kind of detail, coarsest level first (conventions: Multilevel
    two-dimensional discrete wavelet transform; ADR 0761)."""

    approximation: NDArray[np.float64]
    horizontal: list[NDArray[np.float64]]
    vertical: list[NDArray[np.float64]]
    diagonal: list[NDArray[np.float64]]


def dwt2_multilevel(samples: ArrayLike, wavelet: str, levels: int) -> Dwt2Multilevel:
    """``levels`` levels of ``dwt2``, each on the last level's approximation, the details
    coarsest first, on samples below 1 scaled by a power of 2 so no level rounds to the
    subnormals (conventions: Multilevel two-dimensional discrete wavelet transform; ADR 0761)."""
    _wavelet_filters(wavelet)
    x = _matrix_coefficients(samples, "samples")
    if isinstance(levels, bool | np.bool_) or not isinstance(levels, int | np.integer):
        raise ValueError("levels must be an integer")
    if levels < 1:
        raise ValueError("levels must be at least 1")
    if levels >= 63 or x.shape[0] % (1 << int(levels)) or x.shape[1] % (1 << int(levels)):
        raise ValueError("samples must have a number of rows and of columns divisible by 2^levels")
    s = _multilevel_exponent(x)
    a = np.ldexp(x, -s)
    details: list[Dwt2] = []
    for level in range(int(levels)):
        if level:
            _past_the_doubles(a)
        t = dwt2(a, wavelet)
        a = t.approximation
        details.insert(0, t)
    return Dwt2Multilevel(
        np.ldexp(a, s),
        [np.ldexp(t.horizontal, s) for t in details],
        [np.ldexp(t.vertical, s) for t in details],
        [np.ldexp(t.diagonal, s) for t in details],
    )


def idwt2_multilevel(
    approximation: ArrayLike,
    horizontal: Sequence[ArrayLike],
    vertical: Sequence[ArrayLike],
    diagonal: Sequence[ArrayLike],
    wavelet: str,
) -> NDArray[np.float64]:
    """The samples whose ``dwt2_multilevel`` is the arrays: from ``a = approximation``,
    ``a = idwt2(a, h, v, d)`` for each level's details in turn, coarsest first, scaled as
    ``dwt2_multilevel`` (conventions: Multilevel two-dimensional discrete wavelet transform;
    ADR 0761)."""
    _wavelet_filters(wavelet)
    a0 = _matrix_coefficients(approximation, "approximation")
    lists = []
    for given, what in ((horizontal, "horizontal"), (vertical, "vertical"), (diagonal, "diagonal")):
        if isinstance(given, str | bytes) or not isinstance(given, Sequence | np.ndarray):
            raise ValueError(f"{what} must be a sequence of arrays")
        lists.append([_matrix_coefficients(m, what) for m in given])
    hs, vs, ds = lists
    if not hs or len(vs) != len(hs) or len(ds) != len(hs):
        raise ValueError("horizontal, vertical and diagonal must hold the same nonzero count")
    for i, (h, v, d) in enumerate(zip(hs, vs, ds, strict=True)):
        shape = (a0.shape[0] << i, a0.shape[1] << i)
        if h.shape != shape or v.shape != shape or d.shape != shape:
            raise ValueError("each level's details must be the approximation's shape times 2^level")
    s = _multilevel_exponent(a0, *hs, *vs, *ds)
    a = np.ldexp(a0, -s)
    for i, (h, v, d) in enumerate(zip(hs, vs, ds, strict=True)):
        if i:
            _past_the_doubles(a)
        a = idwt2(a, np.ldexp(h, -s), np.ldexp(v, -s), np.ldexp(d, -s), wavelet)
    return np.ldexp(a, s)


def _packet_order(order: object) -> bool:
    # True for frequency order
    if not isinstance(order, str) or order not in ("natural", "frequency"):
        raise ValueError("order must be 'natural' or 'frequency'")
    return order == "frequency"


def wpt(
    samples: ArrayLike, wavelet: str, levels: int, *, order: str = "natural"
) -> list[NDArray[np.float64]]:
    """``levels`` levels of the wavelet packet transform, periodic: every node, approximation
    and detail alike, split by ``dwt``, giving ``2^levels`` arrays of ``N/2^levels``
    coefficients. ``"natural"`` order: node ``n``'s bits from the top are its path, 0 the
    approximation and 1 the detail; ``"frequency"`` order: position ``p`` holds natural node
    ``p XOR (p >> 1)``, the bands from low to high. Scaled as ``dwt_multilevel``
    (conventions: Wavelet packet transform; ADR 0759)."""
    _wavelet_filters(wavelet)
    x = _mono(samples)
    if isinstance(levels, bool | np.bool_) or not isinstance(levels, int | np.integer):
        raise ValueError("levels must be an integer")
    if levels < 1:
        raise ValueError("levels must be at least 1")
    if x.size == 0 or levels >= 63 or x.size % (1 << int(levels)):
        raise ValueError("samples must have a nonzero length divisible by 2^levels")
    frequency = _packet_order(order)
    s = _multilevel_exponent(x)
    nodes = [np.ldexp(x, -s)]
    for level in range(int(levels)):
        split: list[NDArray[np.float64]] = []
        for v in nodes:
            if level:
                _past_the_doubles(v)
            t = dwt(v, wavelet)
            split += [t.approximation, t.detail]
        nodes = split
    if frequency:
        nodes = [nodes[p ^ (p >> 1)] for p in range(len(nodes))]
    return [np.ldexp(v, s) for v in nodes]


def iwpt(
    coefficients: Sequence[ArrayLike], wavelet: str, *, order: str = "natural"
) -> NDArray[np.float64]:
    """The samples whose ``wpt`` is ``coefficients``: pairs of neighbouring nodes in natural
    order joined by ``idwt`` until one remains, scaled as ``idwt_multilevel`` (conventions:
    Wavelet packet transform; ADR 0759)."""
    _wavelet_filters(wavelet)
    if isinstance(coefficients, str | bytes) or not isinstance(coefficients, Sequence | np.ndarray):
        raise ValueError("coefficients must be a sequence of arrays")
    c = [_coefficients(v, "coefficients") for v in coefficients]
    if len(c) < 2 or len(c) & (len(c) - 1):
        raise ValueError("coefficients must hold a power of 2 arrays, at least two")
    if c[0].size == 0 or any(v.size != c[0].size for v in c):
        raise ValueError("the coefficient arrays must have the same nonzero length")
    if _packet_order(order):
        natural = list(c)
        for p, v in enumerate(c):
            natural[p ^ (p >> 1)] = v
        c = natural
    s = _multilevel_exponent(*c)
    nodes = [np.ldexp(v, -s) for v in c]
    first = True
    while len(nodes) > 1:
        if not first:
            for v in nodes:
                _past_the_doubles(v)
        first = False
        nodes = [idwt(nodes[i], nodes[i + 1], wavelet) for i in range(0, len(nodes), 2)]
    return np.ldexp(nodes[0], s)


def _swt_step(
    x: NDArray[np.float64], h: list[float], g: list[float], step: int
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    # a_k = sum h_j x[(k + step j) mod N], d_k likewise with g, scaled as dwt (ADRs 0740, 0757)
    n = x.size
    e = _wavelet_exponent(x)
    xs = np.ldexp(x, -e)
    k = np.arange(n)
    a = np.zeros(n)
    d = np.zeros(n)
    for j in range(len(h)):
        v = xs[(k + step * j) % n]
        a = a + h[j] * v
        d = d + g[j] * v
    with np.errstate(over="ignore"):  # +-inf past the doubles, without a warning (ADR 0766)
        return np.ldexp(a, e), np.ldexp(d, e)


def _iswt_step(
    a: NDArray[np.float64], d: NDArray[np.float64], h: list[float], g: list[float], step: int
) -> NDArray[np.float64]:
    # the transpose with every tap halved: x_i = sum (h_j/2) a[(i - step j) mod N]
    # + (g_j/2) d[(i - step j) mod N]; the halved taps are exact, and their sum |h|/2 + |g|/2 is
    # sum |h|, so dwt's scaling bounds the partial sums as in idwt (ADR 0757)
    n = a.size
    e = _wavelet_exponent(a, d)
    a = np.ldexp(a, -e)
    d = np.ldexp(d, -e)
    k = np.arange(n)
    y = np.zeros(n)
    for j in range(len(h)):
        i = (k - step * j) % n
        y = y + (0.5 * h[j] * a[i] + 0.5 * g[j] * d[i])
    with np.errstate(over="ignore"):  # +-inf past the doubles, without a warning (ADR 0766)
        return np.ldexp(y, e)


def swt(samples: ArrayLike, wavelet: str, levels: int) -> list[NDArray[np.float64]]:
    """``levels`` levels of the stationary (undecimated) wavelet transform, periodic,
    ``[a_L, d_L, d_{L-1}, ..., d_1]``, each as long as the samples: ``a_0`` the samples, level
    ``l`` ``a_l[k] = sum h_j a_{l-1}[(k + 2^(l-1) j) mod N]`` and ``d_l`` likewise with ``g``,
    scaled as ``dwt_multilevel`` (conventions: Stationary wavelet transform; ADR 0757)."""
    h, g = _wavelet_filters(wavelet)
    x = _mono(samples)
    if isinstance(levels, bool | np.bool_) or not isinstance(levels, int | np.integer):
        raise ValueError("levels must be an integer")
    if levels < 1:
        raise ValueError("levels must be at least 1")
    if x.size == 0 or levels >= 63 or x.size % (1 << int(levels)):
        raise ValueError("samples must have a nonzero length divisible by 2^levels")
    s = _multilevel_exponent(x)
    a = np.ldexp(x, -s)
    details: list[NDArray[np.float64]] = []
    for level in range(int(levels)):
        if level:
            _past_the_doubles(a)
        a, d = _swt_step(a, h, g, 1 << level)
        details.insert(0, d)
    return [np.ldexp(v, s) for v in [a, *details]]


def iswt(coefficients: Sequence[ArrayLike], wavelet: str) -> NDArray[np.float64]:
    """The samples whose ``swt`` is ``coefficients``: from ``a = coefficients[0]``, for each later
    array ``d`` at level ``l`` (the first ``L``, the last 1), ``a[i] = sum (h_j/2)
    a[(i - 2^(l-1) j) mod N] + (g_j/2) d[(i - 2^(l-1) j) mod N]``, scaled as ``idwt_multilevel``
    (conventions: Stationary wavelet transform; ADR 0757)."""
    h, g = _wavelet_filters(wavelet)
    if isinstance(coefficients, str | bytes) or not isinstance(coefficients, Sequence | np.ndarray):
        raise ValueError("coefficients must be a sequence of arrays")
    c = [_coefficients(v, "coefficients") for v in coefficients]
    if len(c) < 2:
        raise ValueError("coefficients must hold at least two arrays")
    n = c[0].size
    if n == 0 or any(v.size != n for v in c):
        raise ValueError("the coefficient arrays must have the same nonzero length")
    levels = len(c) - 1
    if levels >= 63 or n % (1 << levels):
        raise ValueError("the arrays' length must be divisible by 2^levels")
    s = _multilevel_exponent(*c)
    a = np.ldexp(c[0], -s)
    for i, d in enumerate(c[1:]):
        if i:
            _past_the_doubles(a)
        a = _iswt_step(a, np.ldexp(d, -s), h, g, 1 << (levels - 1 - i))
    return np.ldexp(a, s)


@dataclass(frozen=True, eq=False)
class Swt2:
    """Several levels of the two-dimensional stationary wavelet transform, every array the
    samples' shape: the coarsest approximation and each kind of detail, coarsest level first
    (conventions: Two-dimensional stationary wavelet transform; ADR 0762)."""

    approximation: NDArray[np.float64]
    horizontal: list[NDArray[np.float64]]
    vertical: list[NDArray[np.float64]]
    diagonal: list[NDArray[np.float64]]


def _swt_axis(
    x: NDArray[np.float64], h: Sequence[float], g: Sequence[float], step: int
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    # swt's sums along axis 0, every column at once
    n = x.shape[0]
    k = np.arange(n)
    a = np.zeros(x.shape)
    d = np.zeros(x.shape)
    for j in range(len(h)):
        v = x[(k + step * j) % n]
        a = a + h[j] * v
        d = d + g[j] * v
    return a, d


def _iswt_axis(
    a: NDArray[np.float64],
    d: NDArray[np.float64],
    h: Sequence[float],
    g: Sequence[float],
    step: int,
) -> NDArray[np.float64]:
    # iswt's sums along axis 0, every column at once, the taps halved
    n = a.shape[0]
    k = np.arange(n)
    y = np.zeros(a.shape)
    for j in range(len(h)):
        i = (k - step * j) % n
        y = y + (0.5 * h[j] * a[i] + 0.5 * g[j] * d[i])
    return y


def _swt2_step(
    x: NDArray[np.float64], h: Sequence[float], g: Sequence[float], step: int
) -> tuple[NDArray[np.float64], ...]:
    # along each row, then down each column, scaled as dwt2 (ADR 0760)
    s = _exponent_2d(x)
    lo, hi = _swt_axis(np.ldexp(x, -s).T, h, g, step)
    aa, ha = _swt_axis(lo.T, h, g, step)
    av, hd = _swt_axis(hi.T, h, g, step)
    with np.errstate(over="ignore"):  # +-inf past the doubles, without a warning (ADR 0766)
        return tuple(np.ldexp(v, s) for v in (aa, ha, av, hd))


def _iswt2_step(
    c: Sequence[NDArray[np.float64]], h: Sequence[float], g: Sequence[float], step: int
) -> NDArray[np.float64]:
    # down each column, then along each row, scaled as idwt2; the halved taps sum to sum |h|
    s = _exponent_2d(*c)
    aa, ha, av, hd = (np.ldexp(v, -s) for v in c)
    lo = _iswt_axis(aa, ha, h, g, step)
    hi = _iswt_axis(av, hd, h, g, step)
    with np.errstate(over="ignore"):  # +-inf past the doubles, without a warning (ADR 0766)
        return np.ldexp(_iswt_axis(lo.T, hi.T, h, g, step).T, s)


def swt2(samples: ArrayLike, wavelet: str, levels: int) -> Swt2:
    """``levels`` levels of the two-dimensional stationary (undecimated) wavelet transform,
    periodic and separable: at level ``l`` ``swt``'s sums with the taps ``2^(l-1)`` apart along
    each row of the last approximation, then down each column; every array the samples' shape,
    the details coarsest first; each level scaled as ``dwt2`` and the whole as
    ``dwt_multilevel`` (conventions: Two-dimensional stationary wavelet transform; ADR 0762)."""
    h, g = _wavelet_filters(wavelet)
    x = _matrix_coefficients(samples, "samples")
    if isinstance(levels, bool | np.bool_) or not isinstance(levels, int | np.integer):
        raise ValueError("levels must be an integer")
    if levels < 1:
        raise ValueError("levels must be at least 1")
    if levels >= 63 or x.shape[0] % (1 << int(levels)) or x.shape[1] % (1 << int(levels)):
        raise ValueError("samples must have a number of rows and of columns divisible by 2^levels")
    s = _multilevel_exponent(x)
    a = np.ldexp(x, -s)
    hs: list[NDArray[np.float64]] = []
    vs: list[NDArray[np.float64]] = []
    ds: list[NDArray[np.float64]] = []
    for level in range(int(levels)):
        if level:
            _past_the_doubles(a)
        a, ha, av, hd = _swt2_step(a, h, g, 1 << level)
        hs.insert(0, np.ldexp(ha, s))
        vs.insert(0, np.ldexp(av, s))
        ds.insert(0, np.ldexp(hd, s))
    return Swt2(np.ldexp(a, s), hs, vs, ds)


def iswt2(
    approximation: ArrayLike,
    horizontal: Sequence[ArrayLike],
    vertical: Sequence[ArrayLike],
    diagonal: Sequence[ArrayLike],
    wavelet: str,
) -> NDArray[np.float64]:
    """The samples whose ``swt2`` is the arrays: from ``a = approximation``, for each level's
    details in turn, coarsest first, ``iswt``'s sums down each column, then along each row;
    each level scaled as ``idwt2`` and the whole as ``idwt_multilevel`` (conventions:
    Two-dimensional stationary wavelet transform; ADR 0762)."""
    h, g = _wavelet_filters(wavelet)
    a0 = _matrix_coefficients(approximation, "approximation")
    lists = []
    for given, what in ((horizontal, "horizontal"), (vertical, "vertical"), (diagonal, "diagonal")):
        if isinstance(given, str | bytes) or not isinstance(given, Sequence | np.ndarray):
            raise ValueError(f"{what} must be a sequence of arrays")
        lists.append([_matrix_coefficients(m, what) for m in given])
    hs, vs, ds = lists
    if not hs or len(vs) != len(hs) or len(ds) != len(hs):
        raise ValueError("horizontal, vertical and diagonal must hold the same nonzero count")
    if any(m.shape != a0.shape for m in (*hs, *vs, *ds)):
        raise ValueError("every coefficient array must have the approximation's shape")
    levels = len(hs)
    if levels >= 63 or a0.shape[0] % (1 << levels) or a0.shape[1] % (1 << levels):
        raise ValueError("the arrays' rows and columns must be divisible by 2^levels")
    s = _multilevel_exponent(a0, *hs, *vs, *ds)
    a = np.ldexp(a0, -s)
    for i, (ha, av, hd) in enumerate(zip(hs, vs, ds, strict=True)):
        if i:
            _past_the_doubles(a)
        c = [a, *(np.ldexp(v, -s) for v in (ha, av, hd))]
        a = _iswt2_step(c, h, g, 1 << (levels - 1 - i))
    return np.ldexp(a, s)


@dataclass(frozen=True, eq=False)
class WaveletDenoise:
    """Denoised samples, the threshold used and the noise level estimated from the finest
    detail (conventions: Wavelet denoising; ADR 0744)."""

    samples: NDArray[np.float64]
    threshold: float
    noise: float


def wavelet_denoise(
    samples: ArrayLike,
    wavelet: str,
    levels: int,
    *,
    threshold: float | None = None,
    mode: str = "soft",
    stationary: bool = False,
) -> WaveletDenoise:
    """Wavelet shrinkage: ``dwt_multilevel``, every detail coefficient shrunk by the threshold
    (``"soft"``: toward 0 by it, ``"hard"``: kept or 0), the approximation kept, then
    ``idwt_multilevel``; with ``stationary``, ``swt`` and ``iswt`` instead, translation-invariant
    (ADR 0758). The noise is ``1.4826 median(|d_1|)``; the threshold, unless given,
    ``noise sqrt(2 ln N)``; all on the samples scaled by the power of 2 that puts their largest
    magnitude in [2^960, 2^961), scaled back once; a denoised sample past the doubles is inf,
    without a warning (conventions: Wavelet denoising; ADRs 0744, 0745, 0747, 0749, 0758 and
    0766)."""
    stationary = flag(stationary, "stationary")
    x = _mono(samples)
    # on the samples scaled so their largest magnitude is in [2^960, 2^961): no coefficient,
    # at most sqrt(N) times it, nor the median or threshold, leaves the doubles, and a sample
    # 2^1982 below the top is still normal; scaled back once (ADRs 0745 and 0747)
    s = _denoise_exponent(x)
    # every swt coefficient is a dwt coefficient of a shifted input, so the bound holds (ADR 0758)
    c = (swt if stationary else dwt_multilevel)(np.ldexp(x, -s), wavelet, levels)
    lam, noise = _denoise_threshold(c[-1], x.size, threshold, mode, s)
    shrunk = [c[0], *(_shrink(d, lam, mode) for d in c[1:])]
    out = np.ldexp((iswt if stationary else idwt_multilevel)(shrunk, wavelet), s)
    return WaveletDenoise(out, *_denoise_report(lam, noise, threshold, s))


_DENOISE_TOP = 960  # wavelet_denoise's scaled top exponent (ADR 0747)


def _denoise_exponent(x: NDArray[np.float64]) -> int:
    # the power of 2 that puts the largest magnitude in [2^960, 2^961) (ADRs 0745 and 0747)
    top = float(np.max(np.abs(x))) if x.size else 0.0
    return math.frexp(top)[1] - 1 - _DENOISE_TOP if top > 0 else 0


def _denoise_threshold(
    finest: NDArray[np.float64], n: int, threshold: float | None, mode: str, s: int
) -> tuple[float, float]:
    """The scaled threshold and noise: the noise ``1.4826 median(|finest|)``, the threshold
    given (scaled by ``2^-s``) or ``noise sqrt(2 ln n)``; ``mode`` checked first."""
    if not isinstance(mode, str) or mode not in ("soft", "hard"):
        raise ValueError("mode must be 'soft' or 'hard'")
    m = np.sort(np.abs(finest), axis=None)
    k = m.size
    med = float(m[k // 2]) if k % 2 else (float(m[k // 2 - 1]) + float(m[k // 2])) / 2
    noise = _MAD_SCALE * med
    if threshold is None:
        return noise * math.sqrt(2 * math.log(n)), noise
    given = real(threshold, "threshold") + 0.0  # -0 reported as 0
    if given < 0:
        raise ValueError("threshold must be at least 0")
    return _ldexp_or_inf(given, -s), noise


def _denoise_report(
    lam: float, noise: float, threshold: float | None, s: int
) -> tuple[float, float]:
    # the threshold as given, else scaled back; the noise scaled back
    lam = _ldexp_or_inf(lam, s) if threshold is None else real(threshold, "threshold") + 0.0
    return lam, _ldexp_or_inf(noise, s)


def _shrink(d: NDArray[np.float64], lam: float, mode: str) -> NDArray[np.float64]:
    # soft: toward 0 by lam; hard: kept or 0
    y = np.zeros(d.shape)
    keep = np.abs(d) > lam
    y[keep] = d[keep] - lam * np.sign(d[keep]) if mode == "soft" else d[keep]
    return y


@dataclass(frozen=True)
class WaveletDenoise2:
    """Denoised two-dimensional samples, the threshold used and the noise level estimated from
    the finest diagonal detail (conventions: Two-dimensional wavelet denoising; ADR 0763)."""

    samples: NDArray[np.float64]
    threshold: float
    noise: float


def wavelet_denoise2(
    samples: ArrayLike,
    wavelet: str,
    levels: int,
    *,
    threshold: float | None = None,
    mode: str = "soft",
    stationary: bool = False,
) -> WaveletDenoise2:
    """Two-dimensional wavelet shrinkage: ``dwt2_multilevel``, every horizontal, vertical and
    diagonal detail coefficient shrunk by the threshold, the approximation kept, then
    ``idwt2_multilevel``; with ``stationary``, ``swt2`` and ``iswt2``. The noise is
    ``1.4826 median(|d_1|)`` over the finest diagonal detail; the threshold, unless given,
    ``noise sqrt(2 ln N)``, ``N`` the number of samples; scaled as ``wavelet_denoise``
    (conventions: Two-dimensional wavelet denoising; ADR 0763)."""
    stationary = flag(stationary, "stationary")
    x = _matrix_coefficients(samples, "samples")
    s = _denoise_exponent(x)
    # the 2-D transforms are orthonormal too: every coefficient is at most sqrt(N) times the top
    c = (swt2 if stationary else dwt2_multilevel)(np.ldexp(x, -s), wavelet, levels)
    lam, noise = _denoise_threshold(c.diagonal[-1], x.size, threshold, mode, s)
    hs, vs, ds = (
        [_shrink(d, lam, mode) for d in m] for m in (c.horizontal, c.vertical, c.diagonal)
    )
    out = (iswt2 if stationary else idwt2_multilevel)(c.approximation, hs, vs, ds, wavelet)
    return WaveletDenoise2(np.ldexp(out, s), *_denoise_report(lam, noise, threshold, s))


def _ldexp_or_inf(v: float, e: int) -> float:
    # math.ldexp raises where the result is past the doubles; here it is inf
    try:
        return math.ldexp(v, e)
    except OverflowError:
        return math.inf


def _eq_terms(
    frequency: float, gain_db: float, q: float, sample_rate: float
) -> tuple[float, float, float, float]:
    fs = _rate(sample_rate)
    f = real(frequency, "frequency")
    if not 0 < f < fs / 2:
        raise ValueError("frequency must be in (0, sample_rate / 2)")
    gd = real(gain_db, "gain_db")
    qq = real(q, "q")
    if not qq > 0:
        raise ValueError("q must be positive")
    a = _amplitude_40(gd)
    if a == 0:  # it divided by zero (ADR 0873)
        raise ValueError("gain_db is too small: 10^(gain_db/40) underflows to 0")
    w0 = 2 * math.pi * (f / fs)  # from f/fs: 2 pi f can overflow or round to a subnormal
    return a, math.cos(w0), math.sin(w0) / (2 * qq), math.sqrt(a)


def _amplitude_40(gain_db: float) -> float:
    """``10^(gain_db/40)``, which must be finite (conventions: Shelving and peaking EQ)."""
    try:
        return float(10 ** (gain_db / 40))
    except OverflowError:
        raise ValueError("gain_db is too large: 10^(gain_db/40) overflows") from None


def _eq_section(b0: float, b1: float, b2: float, a0: float, a1: float, a2: float) -> NDArray[Any]:
    return _usable([[b0 / a0, b1 / a0, b2 / a0, 1.0, a1 / a0, a2 / a0]])


def peaking_eq(
    frequency: float, gain_db: float, q: float, sample_rate: float
) -> NDArray[np.float64]:
    """Peaking EQ section: gain ``gain_db`` at ``frequency``, unity at DC and fs/2
    (conventions: Shelving and peaking EQ; ADR 0282)."""
    a, c, al, _ = _eq_terms(frequency, gain_db, q, sample_rate)
    return _eq_section(1 + al * a, -2 * c, 1 - al * a, 1 + al / a, -2 * c, 1 - al / a)


def low_shelf(
    frequency: float, gain_db: float, q: float, sample_rate: float
) -> NDArray[np.float64]:
    """Low-shelf EQ section: gain ``gain_db`` at DC, unity at fs/2 (conventions: Shelving and
    peaking EQ; ADR 0282)."""
    a, c, al, sa = _eq_terms(frequency, gain_db, q, sample_rate)
    return _eq_section(
        a * ((a + 1) - (a - 1) * c + 2 * sa * al),
        2 * a * ((a - 1) - (a + 1) * c),
        a * ((a + 1) - (a - 1) * c - 2 * sa * al),
        (a + 1) + (a - 1) * c + 2 * sa * al,
        -2 * ((a - 1) + (a + 1) * c),
        (a + 1) + (a - 1) * c - 2 * sa * al,
    )


def high_shelf(
    frequency: float, gain_db: float, q: float, sample_rate: float
) -> NDArray[np.float64]:
    """High-shelf EQ section: unity at DC, gain ``gain_db`` at fs/2 (conventions: Shelving and
    peaking EQ; ADR 0282)."""
    a, c, al, sa = _eq_terms(frequency, gain_db, q, sample_rate)
    return _eq_section(
        a * ((a + 1) + (a - 1) * c + 2 * sa * al),
        -2 * a * ((a - 1) + (a + 1) * c),
        a * ((a + 1) + (a - 1) * c - 2 * sa * al),
        (a + 1) - (a - 1) * c + 2 * sa * al,
        2 * ((a - 1) - (a + 1) * c),
        (a + 1) - (a - 1) * c - 2 * sa * al,
    )


def notch_filter(frequency: float, q: float, sample_rate: float) -> NDArray[np.float64]:
    """Notch section: 0 at ``frequency``, unity at DC and fs/2 (conventions: Notch and peak
    filters; ADR 0698)."""
    _, c, al, _ = _eq_terms(frequency, 0.0, q, sample_rate)
    return _eq_section(1.0, -2 * c, 1.0, 1 + al, -2 * c, 1 - al)


def peak_filter(frequency: float, q: float, sample_rate: float) -> NDArray[np.float64]:
    """Peak (band-pass) section: unity at ``frequency``, 0 at DC and fs/2; the notch's
    complement (conventions: Notch and peak filters; ADR 0698). Not ``peaking_eq``, which
    boosts or cuts."""
    _, c, al, _ = _eq_terms(frequency, 0.0, q, sample_rate)
    return _eq_section(al, 0.0, -al, 1 + al, -2 * c, 1 - al)


def tilt_eq(frequency: float, gain_db: float, sample_rate: float) -> NDArray[np.float64]:
    """Tilt EQ section: ``-gain_db/2`` at DC, ``+gain_db/2`` at fs/2, unity at ``frequency``
    (conventions: Tilt EQ; ADR 0283)."""
    fs = _rate(sample_rate)
    f = real(frequency, "frequency")
    if not 0 < f < fs / 2:
        raise ValueError("frequency must be in (0, sample_rate / 2)")
    big_t = _amplitude_40(real(gain_db, "gain_db"))
    t = math.tan(math.pi * (f / fs))  # from f/fs: pi f can round to a subnormal
    d = 1 + big_t * t
    return _usable([[(big_t + t) / d, (t - big_t) / d, 0.0, 1.0, (big_t * t - 1) / d, 0.0]])


def bessel_lowpass(order: int, cutoff: float, sample_rate: float) -> NDArray[np.float64]:
    """Bessel (maximally flat delay) low-pass by the bilinear transform, as second-order sections,
    -3 dB at ``cutoff`` (conventions: IIR filters)."""
    return _bessel(order, cutoff, sample_rate, high=False)


def bessel_highpass(order: int, cutoff: float, sample_rate: float) -> NDArray[np.float64]:
    """Bessel high-pass by the bilinear transform, as second-order sections, -3 dB at ``cutoff``
    (conventions: IIR filters)."""
    return _bessel(order, cutoff, sample_rate, high=True)


def chebyshev1_lowpass(
    order: int, ripple_db: float, cutoff: float, sample_rate: float
) -> NDArray[np.float64]:
    """Chebyshev type I low-pass by the bilinear transform, as second-order sections: pass-band
    ripple ``ripple_db``, which ``cutoff`` ends (conventions: IIR filters)."""
    return _chebyshev1(order, ripple_db, cutoff, sample_rate, high=False)


def chebyshev1_highpass(
    order: int, ripple_db: float, cutoff: float, sample_rate: float
) -> NDArray[np.float64]:
    """Chebyshev type I high-pass by the bilinear transform, as second-order sections: pass-band
    ripple ``ripple_db``, which starts at ``cutoff`` (conventions: IIR filters)."""
    return _chebyshev1(order, ripple_db, cutoff, sample_rate, high=True)


def chebyshev2_lowpass(
    order: int, attenuation_db: float, cutoff: float, sample_rate: float
) -> NDArray[np.float64]:
    """Chebyshev type II low-pass by the bilinear transform, as second-order sections: flat pass
    band, stop band from ``cutoff`` with peaks at ``-attenuation_db`` (conventions: IIR filters)."""
    return _chebyshev2(order, attenuation_db, cutoff, sample_rate, high=False)


def chebyshev2_highpass(
    order: int, attenuation_db: float, cutoff: float, sample_rate: float
) -> NDArray[np.float64]:
    """Chebyshev type II high-pass by the bilinear transform, as second-order sections: flat pass
    band, stop band up to ``cutoff`` with peaks at ``-attenuation_db`` (conventions: IIR
    filters)."""
    return _chebyshev2(order, attenuation_db, cutoff, sample_rate, high=True)


def elliptic_lowpass(
    order: int, ripple_db: float, attenuation_db: float, cutoff: float, sample_rate: float
) -> NDArray[np.float64]:
    """Elliptic (Cauer) low-pass by the bilinear transform, as second-order sections: pass-band
    ripple ``ripple_db``, which ``cutoff`` ends, and stop-band peaks at ``-attenuation_db``
    (conventions: IIR filters)."""
    return _elliptic(order, ripple_db, attenuation_db, cutoff, sample_rate, high=False)


def elliptic_highpass(
    order: int, ripple_db: float, attenuation_db: float, cutoff: float, sample_rate: float
) -> NDArray[np.float64]:
    """Elliptic (Cauer) high-pass by the bilinear transform, as second-order sections: pass-band
    ripple ``ripple_db`` from ``cutoff``, and stop-band peaks at ``-attenuation_db`` (conventions:
    IIR filters)."""
    return _elliptic(order, ripple_db, attenuation_db, cutoff, sample_rate, high=True)


def _butterworth_band(
    order: int, low: float, high: float, sample_rate: float, stop: bool
) -> NDArray[np.float64]:
    n = _order(order)
    poles = lambda i: cmath.exp(1j * _theta(i, n))  # noqa: E731
    return _band(n, low, high, sample_rate, stop, poles, unit=True)


def _chebyshev_poles(n: int, db: float, name: str, inverse: bool) -> Callable[[int], complex]:
    """Type I prototype poles for ripple ``db`` (``inverse``: type II, their reciprocals, for
    attenuation ``db``)."""
    eps2 = _db_power_ratio(db, name)
    mu = math.asinh(math.sqrt(eps2) if inverse else 1 / math.sqrt(eps2)) / n
    sh, ch = math.sinh(mu), math.cosh(mu)

    def pole(i: int) -> complex:
        p = complex(sh * math.cos(_theta(i, n)), ch * math.sin(_theta(i, n)))
        return 1 / p if inverse else p

    return pole


def _chebyshev1_band(
    order: int, ripple_db: float, low: float, high: float, sample_rate: float, stop: bool
) -> NDArray[np.float64]:
    n = _order(order)
    poles = _chebyshev_poles(n, ripple_db, "ripple_db", False)
    rows = _band(n, low, high, sample_rate, stop, poles)
    if n % 2 == 0:
        rows[0, :3] *= 10 ** (-float(ripple_db) / 20)  # the ripple's low point at the reference
    return rows


def _chebyshev2_band(
    order: int, attenuation_db: float, low: float, high: float, sample_rate: float, stop: bool
) -> NDArray[np.float64]:
    n = _order(order)
    poles = _chebyshev_poles(n, attenuation_db, "attenuation_db", True)
    return _band(n, low, high, sample_rate, stop, poles, lambda i: 1 / math.sin(_theta(i, n)))


def _elliptic_band(
    order: int,
    ripple_db: float,
    attenuation_db: float,
    low: float,
    high: float,
    sample_rate: float,
    stop: bool,
) -> NDArray[np.float64]:
    n = _order(order)
    poles, zeros = _elliptic_prototype(n, ripple_db, attenuation_db)
    rows = _band(n, low, high, sample_rate, stop, poles, zeros)
    if n % 2 == 0:
        rows[0, :3] *= 10 ** (-float(ripple_db) / 20)  # the ripple's low point at the reference
    return rows


def _band(
    n: int,
    low: float,
    high: float,
    sample_rate: float,
    stop: bool,
    prototype: Callable[[int], complex],
    zeros: Callable[[int], float] | None = None,
    unit: bool = False,
) -> NDArray[np.float64]:
    """Band-pass or band-stop sections from the low-pass prototype's poles (edge 1) and, for pair
    ``i``, zeros at ``s = ±j·zeros(i)`` (default: at infinity), with the prototype's gain
    (``unit``: the poles are on the unit circle, so the pair gains are exactly 1)."""
    fs = _rate(sample_rate)
    lo = math.tan(math.pi * _band_edge(low, fs, "low"))
    hi = math.tan(math.pi * _band_edge(high, fs, "high"))
    if lo >= hi:
        raise ValueError("low must be below high")
    w2, bw = lo * hi, hi - lo  # center squared and width, prewarped
    rows: list[list[float]] = []

    def section(sigma: float, m: float, gain: float, zero2: float | None) -> None:
        """Analog section with poles at ``s`` and its conjugate (``sigma = Re s``, ``m = |s|^2``)
        times ``gain``, through the bilinear transform ``s = (1 - z^-1)/(1 + z^-1)``, divided by
        ``a0``; numerator ``s^2 + zero2`` if given, else as for Butterworth."""
        a0 = 1 - 2 * sigma + m
        if zero2 is not None:  # (s^2 + zero2) / ...
            b = [1 + zero2, 2 * (zero2 - 1), 1 + zero2]
        elif stop:  # (s^2 + w2) / ...
            b = [1 + w2, 2 * (w2 - 1), 1 + w2]
        else:  # bw * s / ...
            b = [bw, 0.0, -bw]
        rows.append([*(gain * v / a0 for v in b), 1.0, 2 * (m - 1) / a0, (1 + 2 * sigma + m) / a0])

    if n % 2:  # the real pole p maps to s^2 - c*s + w2, one section whatever its roots
        pr = prototype((n - 1) // 2).real
        cr = bw / pr if stop else bw * pr
        section(cr / 2, w2, 1.0 if stop else -pr, None)
    for i in range(n // 2 - 1, -1, -1):
        p = prototype(i)
        c = bw / p if stop else bw * p  # the pole's two images: roots of s^2 - c*s + w2
        r = cmath.sqrt(c * c - 4 * w2)
        images = sorted([(c + r) / 2, (c - r) / 2], key=abs)
        zero2: list[float | None] = [None, None]
        if zeros is None:
            gain = 1.0 if stop or unit else abs(p)
        else:  # j*omega maps to j*w_hi and j*w_lo, w_hi * w_lo = w2
            d = bw / zeros(i) if stop else bw * zeros(i)
            w_hi = (d + math.sqrt(d * d + 4 * w2)) / 2
            gain = 1.0 if stop else abs(p) / zeros(i)
            zero2 = [(w2 / w_hi) ** 2, w_hi * w_hi]
        for s, z2 in zip(images, zero2, strict=True):
            section(s.real, abs(s) ** 2, gain, z2)
    return _usable(rows)


def bessel_bandpass(order: int, low: float, high: float, sample_rate: float) -> NDArray[np.float64]:
    """Bessel band-pass from the low-pass prototype of that order, by the bilinear transform, as
    ``order`` second-order sections, -3 dB at ``low`` and ``high`` (conventions: IIR filters)."""
    return _bessel_band(order, low, high, sample_rate, stop=False)


def bessel_bandstop(order: int, low: float, high: float, sample_rate: float) -> NDArray[np.float64]:
    """Bessel band-stop from the low-pass prototype of that order, by the bilinear transform, as
    ``order`` second-order sections, -3 dB at ``low`` and ``high`` (conventions: IIR filters)."""
    return _bessel_band(order, low, high, sample_rate, stop=True)


def _allpass_c(f: float, fs: float, what: str) -> float:
    t = math.tan(math.pi * _band_edge(f, fs, what))
    return (t - 1) / (t + 1)


def thiran_allpass(delay: float, order: int) -> NDArray[np.float64]:
    """The denominator ``a`` (``a[0] = 1``) of the Thiran allpass ``z^-N A(1/z) / A(z)`` with
    maximally flat group delay ``delay`` at DC (conventions: Thiran allpass; ADR 0227)."""
    d = real(delay, "delay")
    n = count(order, "order")
    if n < 1:
        raise ValueError("order must be at least 1")
    if not (math.isfinite(d) and d > n - 1):
        raise ValueError("delay must be finite and greater than order - 1")
    a = np.ones(n + 1)
    for k in range(1, n + 1):
        v = -1.0 if k % 2 else 1.0
        for i in range(1, k + 1):
            v *= (n - k + i) / i
        for m in range(n + 1):
            v *= (d + (m - n)) / (d + (k + m - n))  # integers first: D - N + N is D, not 0
        if not math.isfinite(v):  # a ratio overflowed at a subnormal D (ADR 0875)
            raise ValueError("delay is too close to order - 1: a coefficient is past the doubles")
        a[k] = v
    try:  # the step-down, as every IIR design checks its poles (ADR 0876)
        lpc_to_reflection(a)
    except ValueError:
        raise ValueError(
            "delay is too close to order - 1 or too large for the order: the design rounds to a "
            "pole on or outside the unit circle"
        ) from None
    return a


def allpass_first_order(cutoff: float, sample_rate: float) -> NDArray[np.float64]:
    """First-order all-pass section, phase -pi/2 at ``cutoff`` (conventions: IIR filters,
    All-pass sections)."""
    c = _allpass_c(cutoff, _rate(sample_rate), "cutoff")
    return _usable([[c, 1.0, 0.0, 1.0, c, 0.0]])


def allpass_second_order(
    center: float, bandwidth: float, sample_rate: float
) -> NDArray[np.float64]:
    """Second-order all-pass section, phase -pi at ``center`` and -pi/2, -3pi/2 at two frequencies
    ``bandwidth`` apart (conventions: IIR filters, All-pass sections)."""
    fs = _rate(sample_rate)
    d = -math.cos(2 * math.pi * _band_edge(center, fs, "center"))
    c = _allpass_c(bandwidth, fs, "bandwidth")
    return _usable([[-c, d * (1 - c), 1.0, 1.0, d * (1 - c), -c]])


def butterworth_bandpass(
    order: int, low: float, high: float, sample_rate: float
) -> NDArray[np.float64]:
    """Butterworth band-pass from the low-pass prototype of that order, by the bilinear transform,
    as ``order`` second-order sections (conventions: IIR filters)."""
    return _butterworth_band(order, low, high, sample_rate, stop=False)


def butterworth_bandstop(
    order: int, low: float, high: float, sample_rate: float
) -> NDArray[np.float64]:
    """Butterworth band-stop from the low-pass prototype of that order, by the bilinear transform,
    as ``order`` second-order sections (conventions: IIR filters)."""
    return _butterworth_band(order, low, high, sample_rate, stop=True)


def chebyshev1_bandpass(
    order: int, ripple_db: float, low: float, high: float, sample_rate: float
) -> NDArray[np.float64]:
    """Chebyshev type I band-pass from the low-pass prototype of that order: pass band
    ``[low, high]`` rippling by ``ripple_db``, ``order`` second-order sections (conventions: IIR
    filters)."""
    return _chebyshev1_band(order, ripple_db, low, high, sample_rate, stop=False)


def chebyshev1_bandstop(
    order: int, ripple_db: float, low: float, high: float, sample_rate: float
) -> NDArray[np.float64]:
    """Chebyshev type I band-stop from the low-pass prototype of that order: pass bands up to
    ``low`` and from ``high``, rippling by ``ripple_db``, ``order`` second-order sections
    (conventions: IIR filters)."""
    return _chebyshev1_band(order, ripple_db, low, high, sample_rate, stop=True)


def chebyshev2_bandpass(
    order: int, attenuation_db: float, low: float, high: float, sample_rate: float
) -> NDArray[np.float64]:
    """Chebyshev type II band-pass from the low-pass prototype of that order: stop bands up to
    ``low`` and from ``high`` with peaks at ``-attenuation_db``, ``order`` second-order sections
    (conventions: IIR filters)."""
    return _chebyshev2_band(order, attenuation_db, low, high, sample_rate, stop=False)


def chebyshev2_bandstop(
    order: int, attenuation_db: float, low: float, high: float, sample_rate: float
) -> NDArray[np.float64]:
    """Chebyshev type II band-stop from the low-pass prototype of that order: stop band
    ``[low, high]`` with peaks at ``-attenuation_db``, ``order`` second-order sections
    (conventions: IIR filters)."""
    return _chebyshev2_band(order, attenuation_db, low, high, sample_rate, stop=True)


def elliptic_bandpass(
    order: int,
    ripple_db: float,
    attenuation_db: float,
    low: float,
    high: float,
    sample_rate: float,
) -> NDArray[np.float64]:
    """Elliptic (Cauer) band-pass by the bilinear transform, as second-order sections: pass band
    from ``low`` to ``high`` with ripple ``ripple_db``, stop-band peaks at ``-attenuation_db``
    (conventions: IIR filters)."""
    return _elliptic_band(order, ripple_db, attenuation_db, low, high, sample_rate, stop=False)


def elliptic_bandstop(
    order: int,
    ripple_db: float,
    attenuation_db: float,
    low: float,
    high: float,
    sample_rate: float,
) -> NDArray[np.float64]:
    """Elliptic (Cauer) band-stop by the bilinear transform, as second-order sections: pass bands
    below ``low`` and above ``high`` with ripple ``ripple_db``, stop-band peaks between them at
    ``-attenuation_db`` (conventions: IIR filters)."""
    return _elliptic_band(order, ripple_db, attenuation_db, low, high, sample_rate, stop=True)


def sos_response(
    sos: ArrayLike, frequencies: ArrayLike, sample_rate: float
) -> NDArray[np.complex128]:
    """Complex response of a cascade of second-order sections at each frequency."""
    s = _sos(sos)
    fs = _rate(sample_rate)
    raw = np.asarray(frequencies)
    if raw.dtype.kind not in "iuf":
        raise ValueError("frequencies must be real numbers")
    f = raw.astype(np.float64)
    if f.ndim != 1 or not np.all(np.isfinite(f)):
        raise ValueError("frequencies must be a finite 1-D array")
    # z^-1; the angle from f/fs, so 2 pi f can neither overflow nor round to a subnormal
    zi = np.exp(-2j * np.pi * (np.fmod(f, fs) / fs))  # the exact remainder first (ADR 0666)
    h = np.ones(f.size, dtype=np.complex128)
    for b0, b1, b2, a0, a1, a2 in s:
        h *= (b0 + zi * (b1 + zi * b2)) / (a0 + zi * (a1 + zi * a2))
    return h


def sos_group_delay(
    sos: ArrayLike, frequencies: ArrayLike, sample_rate: float
) -> NDArray[np.float64]:
    """Group delay in samples of a cascade of second-order sections: the sum of each section's
    numerator delay minus its denominator's (conventions: IIR filters, Group delay)."""
    s = _sos(sos)
    fs = _rate(sample_rate)
    raw = np.asarray(frequencies)
    if raw.dtype.kind not in "iuf":
        raise ValueError("frequencies must be real numbers")
    f = raw.astype(np.float64)
    if f.ndim != 1 or not np.all(np.isfinite(f)):
        raise ValueError("frequencies must be a finite 1-D array")
    tau = np.zeros(f.size)
    nu = np.fmod(f, fs) / fs  # the exact remainder first (ADR 0666)
    for row in s:
        tau += _poly_delay(row[:3], nu) - _poly_delay(row[3:], nu)
    return tau


class IirFilter:
    """Causal cascade of second-order sections that keeps its state across chunks (conventions:
    IIR filters).

    The first non-empty chunk fixes the filter as real or complex until :meth:`reset`.
    """

    def __init__(self, sos: ArrayLike) -> None:
        self._sos = _sos(sos)
        self._complex: bool | None = None
        self._state: list[list[Any]] = []

    @property
    def sections(self) -> NDArray[np.float64]:
        """A copy of the sections, each with ``a0 = 1``."""
        return self._sos.copy()

    def reset(self) -> None:
        """Forget every sample seen, as if new."""
        self._complex = None
        self._state = []

    def process(self, chunk: ArrayLike) -> NDArray[np.complex128] | NDArray[np.float64]:
        """The next ``len(chunk)`` output samples."""
        a = np.asarray(chunk)
        if a.ndim != 1:
            raise ValueError("chunk must be a 1-D array")
        a = sample_values(a, "chunk")
        is_complex = bool(np.iscomplexobj(a))
        dtype = np.complex128 if is_complex else np.float64
        if a.size == 0:
            empty = np.zeros(0, dtype=np.complex128 if self._complex else np.float64)
            return cast("NDArray[np.complex128] | NDArray[np.float64]", empty)
        if self._complex is None:
            self._complex = is_complex
            self._state = [[0.0, 0.0] for _ in self._sos]
        elif self._complex != is_complex:
            kind = "complex" if self._complex else "real"
            raise ValueError(f"this filter takes {kind} samples until reset()")
        y: list[Any] = np.asarray(a, dtype=dtype).tolist()
        for (b0, b1, b2, _, a1, a2), st in zip(self._sos.tolist(), self._state, strict=True):
            s1, s2 = st  # transposed direct form II
            for i, v in enumerate(y):
                out = b0 * v + s1
                s1 = b1 * v - a1 * out + s2
                s2 = b2 * v - a2 * out
                y[i] = out
            st[0], st[1] = s1, s2
        return cast("NDArray[np.complex128] | NDArray[np.float64]", np.array(y, dtype=dtype))


def _steady_pass(sos: list[list[float]], y: list[Any]) -> None:
    """Runs the sections over ``y`` in place, each starting in its steady state for a constant
    input equal to the first sample it sees."""
    u = y[0]
    for b0, b1, b2, _, a1, a2 in sos:
        g = (b0 + b1 + b2) / (1 + a1 + a2)
        s2 = (b2 - a2 * g) * u  # transposed direct form II, as if u had always been the input
        s1 = (b1 - a1 * g) * u + s2
        for i, v in enumerate(y):
            out = b0 * v + s1
            s1 = b1 * v - a1 * out + s2
            s2 = b2 * v - a2 * out
            y[i] = out
        u = g * u


def zero_phase_filter(
    sos: ArrayLike, samples: ArrayLike, pad: int | None = None
) -> NDArray[np.complex128] | NDArray[np.float64]:
    """The sections run forward, then backward, over the samples extended by ``pad`` samples of
    odd reflection at each end (default ``3·(2·sections + 1)``); zero phase, magnitude ``|H|²``
    (conventions: IIR filters)."""
    s = _sos(sos)
    if np.any(1 + s[:, 4] + s[:, 5] == 0):
        raise ValueError("every section needs 1 + a1 + a2 != 0 (no pole at z = 1)")
    x = _vector(samples, "samples")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite: one non-finite sample spoils every output")
    p = 3 * (2 * s.shape[0] + 1) if pad is None else count(pad, "pad")
    if x.size <= p:
        raise ValueError("samples must be longer than pad")
    ext = np.concatenate([2 * x[0] - x[p:0:-1], x, 2 * x[-1] - x[-2 : -p - 2 : -1]])
    y: list[Any] = ext.tolist()
    rows = s.tolist()
    _steady_pass(rows, y)
    y.reverse()
    _steady_pass(rows, y)
    y.reverse()
    return cast(
        "NDArray[np.complex128] | NDArray[np.float64]", np.array(y[p : p + x.size], dtype=x.dtype)
    )


def _factors(up: int, down: int) -> tuple[int, int]:
    """``(up, down)`` checked and reduced by their greatest common divisor."""
    lu, md = count(up, "up"), count(down, "down")
    if lu < 1 or md < 1:
        raise ValueError("up and down must be at least 1")
    g = math.gcd(lu, md)
    return lu // g, md // g


def resample_taps(up: int, down: int) -> NDArray[np.float64]:
    """Default anti-aliasing taps for :func:`resample`: ``fir_lowpass(20R + 1, 1/(2R), 1)``,
    ``R = max(up, down)`` after reduction. Needs ``R > 1``."""
    r = max(_factors(up, down))
    if r == 1:
        raise ValueError("up and down reduce to 1/1, which needs no filter")
    return fir_lowpass(20 * r + 1, 1 / (2 * r), 1)


def resample(
    x: ArrayLike, up: int, down: int, taps: ArrayLike | None = None
) -> NDArray[np.complex128] | NDArray[np.float64]:
    """Resample by ``up/down`` with the delay removed: output ``m`` is at input time
    ``m * down / up`` (conventions: Resampling)."""
    a = _vector(x, "x")
    if a.size == 0:
        raise ValueError("x must be non-empty")
    lu, md = _factors(up, down)
    if taps is None:
        if lu == md == 1:
            return a.copy()
        h = resample_taps(lu, md)
    else:
        h = _taps(taps)
        if h.size % 2 == 0:
            raise ValueError("resample needs an odd number of taps")
    d = (h.size - 1) // 2
    n_out = -(-a.size * lu // md)
    full = np.convolve(upsample(a, lu), h)
    y = lu * full[d : d + n_out * md : md]
    return cast("NDArray[np.complex128] | NDArray[np.float64]", y)


class Resampler:
    """Causal rational resampler that keeps its state across chunks (conventions: Resampling,
    Streaming resampling). Its stream is ``resample`` with the taps delayed by ``N - 1``.

    The first non-empty chunk fixes the stream as real or complex until :meth:`reset`.
    """

    def __init__(self, up: int, down: int, taps: ArrayLike | None = None) -> None:
        self._l, self._m = _factors(up, down)
        if taps is None:
            h = np.ones(1) if self._l == self._m == 1 else resample_taps(self._l, self._m)
        else:
            h = _taps(taps)
        self._h = h
        t = -(-h.size // self._l)
        poly = np.zeros(self._l * t)
        poly[: h.size] = self._l * h
        self._poly = poly.reshape(t, self._l).T  # row p: L·h[p + t·L], t = 0 … T - 1
        self.reset()

    @property
    def taps(self) -> NDArray[np.float64]:
        """A copy of the taps."""
        return self._h.copy()

    def reset(self) -> None:
        """Forget every sample seen, as if new."""
        self._complex: bool | None = None
        self._count = 0  # inputs so far
        self._next = 0  # index of the next output
        self._hist: NDArray[np.complex128] | NDArray[np.float64] = np.zeros(0)

    def process(self, chunk: ArrayLike) -> NDArray[np.complex128] | NDArray[np.float64]:
        """Every output whose last input is in ``chunk``: ``⌈n·L/M⌉`` in all after ``n`` inputs."""
        a = np.asarray(chunk)
        if a.ndim != 1:
            raise ValueError("chunk must be a 1-D array")
        a = sample_values(a, "chunk")
        is_complex = bool(np.iscomplexobj(a))
        x = np.asarray(a, dtype=np.complex128 if is_complex else np.float64)
        if x.size == 0:
            empty = np.zeros(0, dtype=np.complex128 if self._complex else np.float64)
            return cast("NDArray[np.complex128] | NDArray[np.float64]", empty)
        t = self._poly.shape[1]
        if self._complex is None:
            self._complex = is_complex
            self._hist = cast(
                "NDArray[np.complex128] | NDArray[np.float64]", np.zeros(t - 1, dtype=x.dtype)
            )
        elif self._complex != is_complex:
            kind = "complex" if self._complex else "real"
            raise ValueError(f"this resampler takes {kind} samples until reset()")
        buf = np.concatenate([self._hist, x])  # buf[j] is input count - (T - 1) + j
        total = self._count + x.size
        end = -(-total * self._l // self._m)
        # each new output m's position m·M, less L times the input number of buf[0], is
        # below L·buf.size: start it in Python ints so neither m·M nor M has to fit int64
        k = end - self._next
        start = self._next * self._m - (self._count - (t - 1)) * self._l if k else 0
        step = self._m if k > 1 else 0  # M past int64 only with one output
        d = start + np.arange(k, dtype=np.int64) * step
        base, phase = d // self._l, d % self._l
        idx = base[:, None] - np.arange(t)[None, :]
        y = np.sum(self._poly[phase] * buf[idx], axis=1)
        self._hist = buf[buf.size - (t - 1) :]
        self._count, self._next = total, end
        return cast("NDArray[np.complex128] | NDArray[np.float64]", y)


def interpolate(
    x: ArrayLike, factor: int, taps: ArrayLike | None = None
) -> NDArray[np.complex128] | NDArray[np.float64]:
    """``resample(x, factor, 1, taps)``."""
    return resample(x, factor, 1, taps)


def cic_taps(factor: int, stages: int, *, delay: int = 1) -> NDArray[np.float64]:
    """The ``stages``-fold convolution of ``factor * delay`` ones, the CIC response, unnormalized
    (DC gain ``(factor * delay)**stages``; conventions: CIC decimator; ADR 0229)."""
    r = count(factor, "factor")
    n = count(stages, "stages")
    m = count(delay, "delay")
    if r < 1 or n < 1 or m < 1:
        raise ValueError("factor, stages and delay must be at least 1")
    if n > 64:
        raise ValueError("stages must be at most 64")
    gain = 1
    for _ in range(n):
        gain *= r * m
        if gain > 2**53:
            raise ValueError("(factor * delay)**stages must be at most 2**53")
    box = np.ones(r * m)
    h = np.ones(1)
    for _ in range(n):
        h = np.convolve(h, box)
    return h


def cic_decimate(
    samples: ArrayLike, factor: int, stages: int, *, delay: int = 1
) -> NDArray[np.complex128] | NDArray[np.float64]:
    """CIC decimation by ``factor``: ``y[k] = sum_m h[m] x[k*factor - m]`` with ``h`` from
    ``cic_taps``, causal, unnormalized (conventions: CIC decimator; ADR 0229)."""
    h = cic_taps(factor, stages, delay=delay)
    x = _vector(samples, "samples")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    r = int(factor)
    return np.asarray(np.convolve(x, h)[0 : x.size : r], dtype=x.dtype)


def cic_interpolate(
    samples: ArrayLike, factor: int, stages: int, *, delay: int = 1
) -> NDArray[np.complex128] | NDArray[np.float64]:
    """CIC interpolation by ``factor``: the zero-stuffed input through ``cic_taps``, causal,
    ``len * factor`` samples, unnormalized (conventions: CIC interpolator; ADR 0230)."""
    h = cic_taps(factor, stages, delay=delay)
    x = _vector(samples, "samples")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    r = int(factor)
    y: NDArray[Any] = np.zeros(x.size * r, dtype=x.dtype)
    for p in range(r):
        sub = h[p::r]
        y[p::r] = np.convolve(x, sub)[: x.size]
    return y


def cic_compensator(
    factor: int,
    stages: int,
    num_taps: int,
    cutoff: float,
    sample_rate: float,
    *,
    delay: int = 1,
) -> NDArray[np.float64]:
    """Type-1 frequency-sampling FIR at the low rate whose gain is the inverse of the CIC droop up
    to ``cutoff`` (conventions: CIC droop compensator; ADR 0232)."""
    r = count(factor, "factor")
    n_st = count(stages, "stages")
    m = count(delay, "delay")
    if r < 1:
        raise ValueError("factor must be at least 1")
    if not 1 <= n_st <= 64:
        raise ValueError("stages must be in 1 ... 64")
    if m < 1:
        raise ValueError("delay must be at least 1")
    t = count(num_taps, "num_taps")
    if t < 1 or t % 2 == 0:
        raise ValueError("num_taps must be odd and at least 1")
    fs = _rate(sample_rate)
    fc = real(cutoff, "cutoff")
    if not 0 < fc <= fs / (2 * m):
        raise ValueError("cutoff must be in (0, sample_rate / (2 * delay)]")
    c = (t - 1) // 2
    edge = fc / fs
    d = np.zeros(c + 1)
    for j in range(c + 1):
        f = j / t
        if f > edge:
            continue
        if j == 0:
            d[j] = 1.0
            continue
        a = abs(math.sin(math.pi * m * f) / (r * m * math.sin(math.pi * f / r))) ** n_st
        g = 1.0 / a if a > 0 else math.inf
        if not math.isfinite(g):
            raise ValueError("the compensation gain overflows")
        d[j] = g
    h = np.zeros(t)
    for i in range(t):
        acc = d[0]
        for j in range(1, c + 1):
            acc += 2.0 * d[j] * math.cos(2.0 * math.pi * j * (i - c) / t)
        h[i] = acc / t
    return h


def savgol_coefficients(
    length: int, order: int, *, derivative: int = 0, position: int = 0
) -> NDArray[np.float64]:
    """Savitzky-Golay weights ``c[k + h]``, ``k = -h ... h``: the ``derivative``-th derivative at
    offset ``position`` of the least-squares polynomial of degree ``order``, applied as
    ``sum c[k + h] x[k]`` (conventions: Savitzky-Golay; ADR 0233)."""
    m = count(length, "length")
    if m < 1 or m % 2 == 0:
        raise ValueError("length must be odd and at least 1")
    p = count(order, "order")
    if not 0 <= p < m:
        raise ValueError("order must be in 0 ... length - 1")
    d = count(derivative, "derivative")
    if not 0 <= d <= p:
        raise ValueError("derivative must be in 0 ... order")
    h = (m - 1) // 2
    if isinstance(position, bool | np.bool_):
        raise ValueError("position must be an integer")
    pos = count(abs(position), "position") * (1 if position >= 0 else -1)
    if abs(pos) > h:
        raise ValueError("position must be in -h ... h")
    return _savgol(m, p, d, pos)


def _savgol(m: int, p: int, d: int, pos: int) -> NDArray[np.float64]:
    h = (m - 1) // 2
    s = float(max(h, 1))
    t = [(k - h) / s for k in range(m)]
    q = [[t[k] ** i for k in range(m)] for i in range(p + 1)]
    r = [[0.0] * (p + 1) for _ in range(p + 1)]
    for j in range(p + 1):
        v = q[j]
        for i in range(j):
            dot = 0.0
            for k in range(m):
                dot += q[i][k] * v[k]
            r[i][j] = dot
            v = [v[k] - dot * q[i][k] for k in range(m)]
        nrm = math.sqrt(sum(vk * vk for vk in v))
        r[j][j] = nrm
        q[j] = [vk / nrm for vk in v]
    rhs = [0.0] * (p + 1)
    for i in range(d, p + 1):
        rhs[i] = math.prod(range(i - d + 1, i + 1)) * (pos / s) ** (i - d) / s**d
    z = [0.0] * (p + 1)
    for i in range(p + 1):
        acc = rhs[i]
        for j in range(i):
            acc -= r[j][i] * z[j]
        z[i] = acc / r[i][i]
    c = np.zeros(m)
    for k in range(m):
        acc = 0.0
        for i in range(p + 1):
            acc += q[i][k] * z[i]
        c[k] = acc
    return c


def savgol_filter(
    samples: ArrayLike, length: int, order: int, *, derivative: int = 0
) -> NDArray[np.float64]:
    """Savitzky-Golay smoothing (``derivative=0``) or derivative of real samples, with the edge
    outputs taken from the fit to the first or last window (conventions: Savitzky-Golay; ADR
    0233)."""
    c0 = savgol_coefficients(length, order, derivative=derivative)
    x = _vector(samples, "samples")
    if np.iscomplexobj(x):
        raise ValueError("samples must be real")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    m = c0.size
    if x.size < m:
        raise ValueError("samples must be at least length long")
    h = (m - 1) // 2
    n_x = x.size
    y = np.zeros(n_x)
    for n in range(n_x):
        if n < h:
            c, start = _savgol(m, order, derivative, n - h), 0
        elif n >= n_x - h:
            c, start = _savgol(m, order, derivative, n - (n_x - 1 - h)), n_x - m
        else:
            c, start = c0, n - h
        acc = 0.0
        for j in range(m):
            acc += float(c[j]) * float(x[start + j])
        y[n] = acc
    return y


def median_filter(samples: ArrayLike, length: int) -> NDArray[np.float64]:
    """Running median over a symmetric window of ``length`` samples that shrinks at the ends to
    stay inside the data (conventions: Running median filter; ADR 0234)."""
    m = count(length, "length")
    if m < 1 or m % 2 == 0:
        raise ValueError("length must be odd and at least 1")
    x = _vector(samples, "samples")
    if np.iscomplexobj(x):
        raise ValueError("samples must be real")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    h = (m - 1) // 2
    n_x = x.size
    y = np.empty(n_x)
    for n in range(n_x):
        w = min(h, n, n_x - 1 - n)
        y[n] = np.sort(x[n - w : n + w + 1])[w]
    return y


_MAD_SCALE = 1.4826022185056018  # 1/Phi^-1(3/4) = 1.48260221850560186..., rounded to nearest


def hampel_filter(samples: ArrayLike, length: int, threshold: float = 3.0) -> NDArray[np.float64]:
    """Replaces each sample further than ``threshold`` robust standard deviations (1.4826 MAD)
    from its window median by that median (conventions: Hampel filter; ADR 0235)."""
    m = count(length, "length")
    if m < 1 or m % 2 == 0:
        raise ValueError("length must be odd and at least 1")
    t = real(threshold, "threshold")
    if t < 0:
        raise ValueError("threshold must be non-negative")
    x = _vector(samples, "samples")
    if np.iscomplexobj(x):
        raise ValueError("samples must be real")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    h = (m - 1) // 2
    n_x = x.size
    y = x.copy()
    k = t * _MAD_SCALE
    for n in range(n_x):
        w = min(h, n, n_x - 1 - n)
        win = x[n - w : n + w + 1]
        med = float(np.sort(win)[w])
        mad = float(np.sort(np.abs(win - med))[w])
        if abs(float(x[n]) - med) > k * mad:
            y[n] = med
    return np.asarray(y, dtype=np.float64)


def hodrick_prescott(samples: ArrayLike, smoothing: float) -> NDArray[np.float64]:
    """Hodrick-Prescott trend: the ``t`` minimising ``sum (x - t)^2 + smoothing sum (D2 t)^2``,
    ``D2`` the second difference (conventions: Hodrick-Prescott filter; ADR 0710). The
    Whittaker-Eilers smoother of order 2 (ADR 0715)."""
    return whittaker_eilers(samples, smoothing, order=2)


def _band_ldl_solve(rows: list[list[float]], rhs: list[float]) -> list[float]:
    """Solves ``A z = rhs`` for a symmetric banded ``A`` given as ``rows[i][q] = A[i, i - q]``,
    by banded ``LDL^T`` with sums from the nearest term outwards (ADRs 0710, 0715)."""
    dd, low = _band_ldl_factor(rows)
    return _band_ldl_apply(dd, low, rhs)


def _seminormal_solve(diff: list[float], s: float, rhs: list[float]) -> list[float]:
    """Solves ``(s^2 I + Dd Dd^T) z = rhs`` as ``R^T R z = rhs``, ``R`` the banded triangle of
    ``[Dd^T; s I]`` by Givens rotations: row ``j`` of ``Dd^T``, then once column ``j - d`` has
    all of them, row ``j - d`` of ``s I`` (conventions: Whittaker-Eilers smoother; ADR 0731)."""
    m, d = len(rhs), len(diff) - 1
    n = m + d
    # r[c][q] = R[c, c + q]; a row of R is set by the first row to reach its column, and
    # column c is reached by row c of Dd^T, whose entry there is diff[0] = +-1
    r = [[0.0] * (d + 1) for _ in range(m)]
    filled = [False] * m

    def rotate(u: list[float], c: int) -> None:
        # u holds the row's entries at columns c, ..., c + d
        while c < m:
            if u[0] != 0:
                if not filled[c]:
                    r[c], filled[c] = u, True
                    return
                row = r[c]
                a, g = row[0], u[0]
                big = max(abs(a), abs(g))
                ps, qs = a / big, g / big
                rho = big * math.sqrt(ps * ps + qs * qs)
                cs, sn = a / rho, g / rho
                r[c] = [rho] + [cs * row[q] + sn * u[q] for q in range(1, d + 1)]
                u = [cs * u[q] - sn * row[q] for q in range(d + 1)]
            u = [*u[1:], 0.0]
            c += 1
            if not any(u):
                return

    for j in range(n):
        # row j of Dd^T: Dd[i, j] = diff[j - i] at columns i = j - d, ..., j below m
        c0 = max(j - d, 0)
        rotate([diff[j - c0 - q] if c0 + q <= min(j, m - 1) else 0.0 for q in range(d + 1)], c0)
        if j >= d:
            rotate([s] + [0.0] * d, j - d)
    # R^T w = rhs, then R z = w
    w = [0.0] * m
    for i in range(m):
        v = rhs[i]
        for q in range(1, min(d, i) + 1):
            v -= r[i - q][q] * w[i - q]
        w[i] = v / r[i][0]
    z = [0.0] * m
    for i in range(m - 1, -1, -1):
        v = w[i]
        for q in range(1, min(d, m - 1 - i) + 1):
            v -= r[i][q] * z[i + q]
        z[i] = v / r[i][0]
    return z


def _band_ldl_factor(rows: list[list[float]]) -> tuple[list[float], list[list[float]]]:
    """``A = L D L^T`` for a symmetric banded ``A``: ``D`` and ``low[i][q] = L[i, i - q]``."""
    m = len(rows)
    d = len(rows[0]) - 1 if m else 0
    dd = [0.0] * m
    low = [[0.0] * (d + 1) for _ in range(m)]
    for i in range(m):
        for q in range(min(i, d), 0, -1):
            j = i - q
            v = rows[i][q]
            for k in range(j - 1, max(i - d, 0) - 1, -1):
                v -= low[i][i - k] * low[j][j - k] * dd[k]
            low[i][q] = v / dd[j]
        v = rows[i][0]
        for k in range(i - 1, max(i - d, 0) - 1, -1):
            v -= low[i][i - k] * low[i][i - k] * dd[k]
        dd[i] = v
    return dd, low


def _band_ldl_apply(dd: list[float], low: list[list[float]], rhs: list[float]) -> list[float]:
    """Solves ``L D L^T z = rhs`` from ``_band_ldl_factor``'s factors."""
    m = len(dd)
    d = len(low[0]) - 1 if m else 0
    w = [0.0] * m
    for i in range(m):
        v = rhs[i]
        for k in range(i - 1, max(i - d, 0) - 1, -1):
            v -= low[i][i - k] * w[k]
        w[i] = v
    z = [0.0] * m
    for i in range(m - 1, -1, -1):
        v = w[i] / dd[i]
        for k in range(i + 1, min(i + d, m - 1) + 1):
            v -= low[k][k - i] * z[k]
        z[i] = v
    return z


def whittaker_eilers(
    samples: ArrayLike,
    smoothing: float,
    *,
    order: int = 2,
    weights: ArrayLike | None = None,
) -> NDArray[np.float64]:
    """Whittaker-Eilers smoother: the ``t`` minimising
    ``sum w (x - t)^2 + smoothing sum (Dd t)^2``, ``Dd`` the difference of order ``order`` and
    ``w`` the ``weights``, 1 if omitted and 0 for a gap (conventions: Whittaker-Eilers smoother;
    ADRs 0715, 0720, 0739)."""
    d = count(order, "order")
    if not 1 <= d <= 10:
        raise ValueError("order must be from 1 to 10")
    lam = real(smoothing, "smoothing")
    if lam < 0:
        raise ValueError("smoothing must be at least 0")
    x = _vector(samples, "samples")
    if np.iscomplexobj(x):
        raise ValueError("samples must be real")
    if x.size == 0:
        raise ValueError("samples must not be empty")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    wt: list[float] | None = None
    if weights is not None:
        wv = _vector(weights, "weights")
        if np.iscomplexobj(wv):
            raise ValueError("weights must be real")
        if wv.size != x.size:
            raise ValueError("weights must be as long as samples")
        if not np.all(np.isfinite(wv)) or np.any(wv < 0):
            raise ValueError("weights must be finite and at least 0")
        wt = [float(v) for v in wv]
    peak = float(np.max(np.abs(x)))
    n = x.size
    if n <= d or lam == 0:
        return np.array(x, dtype=np.float64)
    if wt is not None and sum(v > 0 for v in wt) < d:
        raise ValueError("at least order weights must be above 0")
    if peak == 0:
        return np.array(x, dtype=np.float64)
    # at a power-of-2 scale near 1, so the differences cannot overflow
    e = math.frexp(peak)[1]
    y = np.ldexp(x, -e).tolist()
    if wt is not None:
        with np.errstate(over="ignore"):
            trend = np.ldexp(np.array(_weighted_trend(y, wt, lam, d)), e)
        if not np.all(np.isfinite(trend)):
            raise ValueError("the trend exceeds the largest double")
        return np.asarray(trend, dtype=np.float64)
    # the difference coefficients, and the band of Dd Dd^T: (-1)^k C(2d, d + k)
    diff = [float((-1) ** (d - j) * math.comb(d, j)) for j in range(d + 1)]
    band = [float((-1) ** k * math.comb(2 * d, d + k)) for k in range(d + 1)]
    # the cycle is Dd^T z with (I/lam + Dd Dd^T) z = Dd y
    m = n - d
    rhs = [0.0] * m
    for i in range(m):
        v = diff[0] * y[i]
        for j in range(1, d + 1):
            v += diff[j] * y[i + j]
        rhs[i] = v
    if lam <= 1:
        # that inverse is lam (I + lam Dd Dd^T)^-1, so no lam multiplies the samples
        m0 = 1.0 + band[0] * lam
        off = [band[q] * lam for q in range(d + 1)]
        z = [v * lam for v in _band_ldl_solve([[m0, *off[1:]] for _ in range(m)], rhs)]
    else:
        # formed, I/lam + Dd Dd^T loses I/lam's digits as lam grows; R^T R from rotations of
        # [Dd^T; I/sqrt(lam)] keeps them (ADR 0731)
        z = _seminormal_solve(diff, 1.0 / math.sqrt(lam), rhs)
    zz = [0.0] * d + z + [0.0] * d
    t = [0.0] * n
    for i in range(n):
        c = diff[0] * zz[i + d]
        for j in range(1, d + 1):
            c += diff[j] * zz[i + d - j]
        t[i] = y[i] - c
    with np.errstate(over="ignore"):
        trend = np.ldexp(np.array(t), e)
    # where the trend extrapolates past the largest double (ADRs 0723, 0725)
    if not np.all(np.isfinite(trend)):
        raise ValueError("the trend exceeds the largest double")
    return np.asarray(trend, dtype=np.float64)


def whittaker_eilers_cv(
    samples: ArrayLike, smoothing: float, *, order: int = 2, weights: ArrayLike | None = None
) -> float:
    """Leave-one-out cross-validation score of the Whittaker-Eilers smoother:
    ``sqrt(sum(w e^2) / sum(w))``, ``e = (x - t) / (1 - h)``, ``h`` the diagonal of
    ``(W + smoothing Dd^T Dd)^-1 W``, ``w`` the ``weights`` (1 if omitted, 0 for a gap): the
    weighted root mean square of each sample's error when predicted by the smoother of the
    others; the smoothing that minimises it is the cross-validated choice (conventions:
    Whittaker-Eilers cross-validation; ADRs 0726 and 0746)."""
    d = count(order, "order")
    if not 1 <= d <= 10:
        raise ValueError("order must be from 1 to 10")
    lam = real(smoothing, "smoothing")
    if lam <= 0:
        raise ValueError("smoothing must be above 0")
    x = _vector(samples, "samples")
    if np.iscomplexobj(x):
        raise ValueError("samples must be real")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    n = x.size
    if n <= d:
        raise ValueError("samples must be longer than order")
    # unweighted is every weight 1
    wt = [1.0] * n
    if weights is not None:
        wv = _vector(weights, "weights")
        if np.iscomplexobj(wv):
            raise ValueError("weights must be real")
        if wv.size != n:
            raise ValueError("weights must be as long as samples")
        if not np.all(np.isfinite(wv)) or np.any(wv < 0):
            raise ValueError("weights must be finite and at least 0")
        wt = [float(v) for v in wv]
        # each refit leaves one out and needs order weights above 0
        if sum(v > 0 for v in wt) <= d:
            raise ValueError("more than order weights must be above 0")
        # a gap's sample is unused, so it neither sets the scale nor is scaled (ADR 0752)
        x = np.where(wv > 0, x, 0.0)
    peak = float(np.max(np.abs(x)))
    if peak == 0:
        return 0.0
    e = math.frexp(peak)[1]
    y = np.ldexp(x, -e).tolist()
    # each refit is solved directly, weighted or not: unweighted, 1 - h_ii cancels terms of Z's
    # size, up to 1e-6 off at order 6; solved so, a smoothing far above the weights needs no
    # lowering (ADR 0754, after ADR 0751)
    return _rms_score(_weighted_loo(y, wt, lam, d), wt, e)


def _weighted_loo(y: list[float], wt: list[float], lam: float, d: int) -> list[float]:
    """Each leave-one-out error ``y_i - t_i`` of the weighted smoother, ``t`` the trend of the
    other samples, 0 at a gap (ADR 0753). Gaps at either end are dropped first: the trend over
    them continues the polynomial through its neighbours, so they change no other error
    (ADR 0750)."""
    lo = next(i for i, v in enumerate(wt) if v > 0)
    hi = max(i for i, v in enumerate(wt) if v > 0) + 1
    if lo > 0 or hi < len(y):
        inner = _weighted_loo(y[lo:hi], wt[lo:hi], lam, d)
        return [0.0] * lo + inner + [0.0] * (len(y) - hi)
    # each refit is the least-squares solution of [S; Dd] t = [S y; 0] without sample i's row;
    # no row reaches both a column before i and one from i + d on, so Givens rotations eliminate
    # the columns before i (forward, f) and those from i + d on (backward, b) apart, leaving
    # each a triangle over the window of columns [i, i + d); those, with the samples inside the
    # window after i, solve for t_i. Every step is a rotation, so each refit is solved stably,
    # with no 1 - h to cancel (ADR 0753)
    n = len(y)
    diff, s = _weighted_rows(wt, lam, d)
    b: list[list[list[float]]] = [[] for _ in range(n)]
    cur: list[list[float]] = []
    for i in range(n - 1, -1, -1):
        width = min(d + 1, n - i)
        rows = [[0.0, *row] for row in cur]
        if width == d + 1:
            if s[i + d] > 0:
                rows.append([0.0] * d + [s[i + d], s[i + d] * y[i + d]])
            rows.append([*diff, 0.0])
            # column i + d eliminated first: the rows' columns reversed, triangulated, the
            # first row dropped and the columns put back
            tri = _givens_triangle([[*row[-2::-1], row[-1]] for row in rows], width)
            cur = [[*row[-2:0:-1], row[-1]] for row in tri[1:]]
        else:
            cur = rows
        b[i] = cur
    loo = [0.0] * n
    f: list[list[float]] = []
    for i in range(n):
        width = min(d, n - i)
        if s[i] > 0:
            rows = [*f, *b[i]]
            for j in range(i + 1, i + width):
                if s[j] > 0:
                    rows.append(
                        [0.0] * (j - i) + [s[j]] + [0.0] * (width - 1 - j + i) + [s[j] * y[j]]
                    )
            tri = _givens_triangle(rows, width)
            sol = [0.0] * width
            for c in range(width - 1, -1, -1):
                if tri[c][c] == 0:
                    raise ValueError("the weighted system is singular in doubles")
                v = tri[c][-1]
                for q in range(c + 1, width):
                    v -= tri[c][q] * sol[q]
                sol[c] = v / tri[c][c]
            loo[i] = y[i] - sol[0]
        # f for i + 1: sample i's row and difference row i added, column i eliminated
        width = min(d + 1, n - i)
        rows = [[*row[:-1], *[0.0] * (width - len(row) + 1), row[-1]] for row in f]
        if s[i] > 0:
            rows.append([s[i]] + [0.0] * (width - 1) + [s[i] * y[i]])
        if width == d + 1:
            rows.append([*diff, 0.0])
        f = [row[1:] for row in _givens_triangle(rows, width)[1:]]
    return loo


def _givens_triangle(rows: list[list[float]], width: int) -> list[list[float]]:
    """The rows (``width`` coefficients and a right-hand side each) rotated into an upper
    triangle of ``width`` rows, a row of zeros where a column has none (ADR 0753)."""
    out: list[list[float] | None] = [None] * width
    for row in rows:
        u = list(row)
        for c in range(width):
            if u[c] == 0:
                continue
            top = out[c]
            if top is None:
                out[c] = u
                break
            a, g = top[c], u[c]
            m = max(abs(a), abs(g))
            ps, qs = a / m, g / m
            rho = m * math.sqrt(ps * ps + qs * qs)
            # as _weighted_trend: neither the cosine nor the sine is formed (ADR 0724)
            out[c] = [_over(a, top[q], rho) + _over(g, u[q], rho) for q in range(width + 1)]
            u = [_over(a, u[q], rho) - _over(g, top[q], rho) for q in range(width + 1)]
            u[c] = 0.0
    return [row if row is not None else [0.0] * (width + 1) for row in out]


def _rms_score(loo: list[float], wt: list[float], e: int) -> float:
    """``sqrt(sum(w loo^2) / sum(w))`` times ``2^e``: each term ``w loo^2`` from the factors'
    mantissas and exponents, summed relative to the largest, and the weights scaled by the
    largest's power of 2, so no sum overflows or underflows and the power of 2 is applied once
    (ADRs 0726, 0746 and 0752)."""
    kmax = math.frexp(max(wt))[1]
    terms = []
    for v, w in zip(loo, wt, strict=True):
        if v != 0 and w > 0:
            mw, kw = math.frexp(w)
            mv, kv = math.frexp(v)
            terms.append((mw * mv * mv, kw - kmax + 2 * kv))
    if not terms:
        return 0.0
    top = max(k for _, k in terms)
    top -= top % 2
    num = 0.0
    for m, k in terms:
        num += math.ldexp(m, k - top)
    den = 0.0
    for w in wt:
        den += math.ldexp(w, -kmax)
    with np.errstate(over="ignore"):
        score = float(np.ldexp(math.sqrt(num / den), top // 2 + e))
    if not math.isfinite(score):
        raise ValueError("the score exceeds the largest double")
    return score


def _sqrt_ratio(w: float, lam: float) -> tuple[float, int]:
    """``sqrt(w/lam)`` as ``(m, e)``, ``m 2^e`` with ``m`` from 1/sqrt(2) to 2, without forming
    ``w/lam``, which can underflow: from the mantissas' quotient and half the exponents'
    difference (ADR 0721)."""
    mw, ew = math.frexp(w)
    ml, el = math.frexp(lam)
    q, e = mw / ml, ew - el
    if e % 2:
        q, e = 2 * q, e - 1
    return math.sqrt(q), e // 2


def _over(p: float, x: float, rho: float) -> float:
    """``p x / rho`` with the larger factor divided first, so the quotient is normal unless the
    product is negligible (ADR 0724)."""
    return p * (x / rho) if abs(x) >= abs(p) else (p / rho) * x


def _weighted_rows(wt: list[float], lam: float, d: int) -> tuple[list[float], list[float]]:
    """The difference row and the diagonal of ``S = sqrt(W/lam)``, both times the same power of
    2 (ADRs 0721, 0724)."""
    roots = [_sqrt_ratio(v, lam) if v > 0 else (0.0, 0) for v in wt]
    top = max(e for v, (_, e) in zip(wt, roots, strict=True) if v > 0)
    if top > 1000:
        # so the rotations' sums stay finite
        raise ValueError("the weights are too large against the smoothing for doubles")
    # [S; Dd] times 2^k, which leaves t alone, so its largest entry is near 2^900: every
    # sqrt(w/lam) is then normal, and so is each S row's right-hand side (ADR 0724)
    k = max(0, 900 - max(top, 5))
    diff = [math.ldexp((-1) ** (d - j) * math.comb(d, j), k) for j in range(d + 1)]
    s = [math.ldexp(m, e + k) for m, e in roots]
    return diff, s


def _weighted_trend(y: list[float], wt: list[float], lam: float, d: int) -> list[float]:
    """The least-squares solution of ``[S; Dd] t = [S y; 0]``, ``S = sqrt(W/lam)``, which is
    ``(W + lam Dd^T Dd) t = W y``, by Givens rotations into a banded ``R`` (ADR 0721)."""
    n = len(y)
    diff, s = _weighted_rows(wt, lam, d)
    # r[c][q] = R[c, c + q]; a row of R is set by the first row to reach its column
    r = [[0.0] * (d + 1) for _ in range(n)]
    rr = [0.0] * n
    filled = [False] * n

    def rotate(u: list[float], b: float, c: int) -> None:
        # u holds the row's entries at columns c, ..., c + d, b its right-hand side
        while c < n:
            if u[0] != 0:
                if not filled[c]:
                    if u[0] < 0:
                        u, b = [-v for v in u], -b
                    r[c], rr[c], filled[c] = u, b, True
                    return
                row = r[c]
                a, g = row[0], u[0]
                m = max(a, abs(g))
                ps, qs = a / m, g / m
                rho = m * math.sqrt(ps * ps + qs * qs)
                # the cosine a/rho or the sine g/rho can be below the normal doubles, so neither
                # is formed: each product p x/rho divides its larger factor by rho
                nu = [_over(a, u[q], rho) - _over(g, row[q], rho) for q in range(d + 1)]
                r[c] = [rho] + [
                    _over(a, row[q], rho) + _over(g, u[q], rho) for q in range(1, d + 1)
                ]
                rr[c], b = (
                    _over(a, rr[c], rho) + _over(g, b, rho),
                    _over(a, b, rho) - _over(g, rr[c], rho),
                )
                u = nu
            u = [*u[1:], 0.0]
            c += 1
            # the rest of the row is zero past column j + d, so it has nothing left to rotate
            if not any(u):
                return

    for j in range(n):
        if j < n - d:
            rotate(list(diff), 0.0, j)
        if s[j] > 0:
            rotate([s[j]] + [0.0] * d, s[j] * y[j], j)
    t = [0.0] * n
    for i in range(n - 1, -1, -1):
        if not filled[i]:
            raise ValueError("the weighted system is singular in doubles")
        v = rr[i]
        for q in range(1, min(d, n - 1 - i) + 1):
            v -= r[i][q] * t[i + q]
        t[i] = v / r[i][0]
    return t


def lowess(
    samples: ArrayLike,
    span: int,
    *,
    iterations: int = 3,
    degree: int = 1,
    positions: ArrayLike | None = None,
) -> NDArray[np.float64]:
    """Cleveland's robust locally weighted polynomial of ``degree`` 0, 1 (LOWESS) or 2 (LOESS)
    over windows of ``span`` samples, with ``iterations`` bisquare robustness passes, the samples
    at 0, 1, ... or at nondecreasing ``positions`` (conventions: LOWESS; ADRs 0713, 0728,
    0733, 0734, 0735, 0737, 0738)."""
    k = count(span, "span")
    passes = count(iterations, "iterations")
    g = count(degree, "degree")
    x = _vector(samples, "samples")
    if np.iscomplexobj(x):
        raise ValueError("samples must be real")
    n = x.size
    if n < 2:
        raise ValueError("there must be at least 2 samples")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    if not 2 <= k <= n:
        raise ValueError("span must be from 2 to the number of samples")
    if passes < 0:
        raise ValueError("iterations must be at least 0")
    if not 0 <= g <= 2:
        raise ValueError("degree must be 0, 1 or 2")
    at = None
    if positions is not None:
        pos = _vector(positions, "positions")
        if np.iscomplexobj(pos):
            raise ValueError("positions must be real")
        if pos.size != n:
            raise ValueError("positions must have one value per sample")
        if not np.all(np.isfinite(pos)):
            raise ValueError("positions must be finite")
        if np.any(pos[1:] < pos[:-1]):
            raise ValueError("positions must be nondecreasing")
        at = _lowess_offsets(np.asarray(pos, dtype=np.float64), k)
    # at a power-of-2 scale near 1, so no sum can overflow; the result scales back exactly
    e = math.frexp(float(np.max(np.abs(x))))[1]
    y = np.ldexp(np.asarray(x, dtype=np.float64), -e)
    stop = math.ldexp(float(np.max(np.abs(y))), -36)
    delta = np.ones(n)
    for step in range(passes + 1):
        fit = _lowess_fit(y, delta, k, g) if at is None else _lowess_fit_at(y, delta, at, g)
        if step == passes:
            break
        r = y - fit
        s6 = 6.0 * float(np.median(np.abs(r)))
        if s6 <= stop:
            break
        u = r / s6
        delta = np.where(np.abs(u) < 1, (1.0 - u * u) ** 2, 0.0)
    with np.errstate(over="ignore"):
        out = np.ldexp(fit, e)
    # a fit past the largest double by no more than LOWESS's rounding, 2^-46 + k 2^-52 of it
    # (exact), is that double (ADRs 0732, 0734)
    near = np.isinf(out) & (np.abs(np.ldexp(fit, e - 1024)) <= 1.0 + (2.0**-46 + k * 2.0**-52))
    out = np.where(near, np.copysign(np.finfo(np.float64).max, fit), out)
    # where the local fit extrapolates past the largest double (ADR 0729)
    if not np.all(np.isfinite(out)):
        raise ValueError("the fit exceeds the largest double")
    return np.asarray(out, dtype=np.float64)


def lowess_span(fraction: float, length: int) -> int:
    """The LOWESS span of a ``fraction`` of ``length`` samples: ``floor(fraction·length + 2^-23)``
    in exact arithmetic, at least 2 and at most ``length``, so that 0.3 of 10 is 3
    (conventions: LOWESS; ADR 0748)."""
    f = real(fraction, "fraction")
    n = count(length, "length")
    if not 0 < f <= 1:
        raise ValueError("fraction must be above 0 and at most 1")
    if n < 2:
        raise ValueError("length must be at least 2")
    p, q = f.as_integer_ratio()  # q is a power of 2
    # at most n: fraction is at most 1, so fraction·length + 2^-23 is below length + 1
    return max((p * n * 2**23 + q) // (q * 2**23), 2)


def _lowess_fit(
    y: NDArray[np.float64], delta: NDArray[np.float64], k: int, degree: int
) -> NDArray[np.float64]:
    """Every window's weighted polynomial at its own index, by Givens rotations of the rows
    ``sqrt(w)(1, d, ..., d^degree | y)`` taken in order, all windows at once (conventions: LOWESS;
    ADRs 0727, 0728)."""
    n = y.size
    i = np.arange(n)
    lo = np.minimum(np.maximum(i - k // 2, 0), n - k)
    h = np.maximum(i - lo, lo + k - 1 - i).astype(np.float64)
    cols = degree + 1
    r = [[np.zeros(n) for _ in range(cols)] for _ in range(cols)]
    b = [np.zeros(n) for _ in range(cols)]
    m = np.zeros(n, dtype=np.int64)
    for j in range(k):
        d = (lo + j - i).astype(np.float64)
        q = np.abs(d) / h
        t = 1.0 - q * q * q
        w = delta[lo + j] * (t * t * t)
        m += w > 0
        row = [np.sqrt(w)]
        for _ in range(degree):
            row.append(row[-1] * d)
        xb = row[0] * y[lo + j]
        # a row of weight 0 meets c = 1, s = 0 and changes nothing
        for p in range(cols):
            r[p][p], c, sn = _givens(r[p][p], row[p])
            for u in range(p + 1, cols):
                r[p][u], row[u] = c * r[p][u] + sn * row[u], c * row[u] - sn * r[p][u]
            b[p], xb = c * b[p] + sn * xb, c * xb - sn * b[p]
    # m samples with weight above 0 fix a polynomial of degree m - 1 at most; none leaves the
    # sample itself
    used = np.minimum(degree, m - 1)
    fit = np.array(y, dtype=np.float64)
    with np.errstate(divide="ignore", invalid="ignore"):
        for g in range(cols):
            a = [np.zeros(n)] * (g + 1)
            for p in range(g, -1, -1):
                v = b[p]
                for u in range(p + 1, g + 1):
                    v = v - r[p][u] * a[u]
                a[p] = v / r[p][p]
            fit = np.where(used == g, a[0], fit)
    return fit


_LowessAt = tuple[NDArray[np.float64], int, NDArray[np.int64], NDArray[np.bool_]]


def _lowess_offsets(pos: NDArray[np.float64], k: int) -> _LowessAt:
    """The positions, the span, each sample's window start ``lo`` by Cleveland's sliding rule,
    and where a window's width overflows, so that its offsets are taken at half scale
    (conventions: LOWESS; ADR 0733)."""
    n = pos.size
    p = pos.tolist()
    lo = np.empty(n, dtype=np.int64)
    left = 0
    for i in range(n):
        # moved right while its far end is further than the next position past the window; the
        # two distances add to at most 2M, so at most one overflows, and infinity compares with
        # the other as the exact distance would
        while left + k < n and p[i] - p[left] > p[left + k] - p[i]:
            left += 1
        lo[i] = left
    with np.errstate(over="ignore"):
        half = np.isinf(pos[lo + k - 1] - pos[lo])
    return pos, k, lo, half


def _lowess_fit_at(
    y: NDArray[np.float64], delta: NDArray[np.float64], at: _LowessAt, degree: int
) -> NDArray[np.float64]:
    """``_lowess_fit`` at positions: the rows are ``sqrt(w)(v, ..., v^g, 1 | y)``, ``v = d/s``,
    ``s`` the largest ``|d|`` that weighs, so ``|v| <= 1`` with 1 reached however close the
    positions, and an entry whose square underflows in a rotation is below the rounding of its
    column. The constant column is last, so the fit at the sample is ``b_g/r_gg`` and no
    back-substitution cancels coefficients that grow as the positions close in (ADR 0737). The
    degree is capped by the distinct ``v`` that weigh and by a pivot rounded to 0 (conventions:
    LOWESS; ADR 0733)."""
    pos, k, lo, half = at
    n = pos.size
    h = np.maximum(
        -_lowess_offset(pos, pos, lo, half, 0), _lowess_offset(pos, pos, lo, half, k - 1)
    )
    safe_h = np.where(h > 0, h, 1.0)
    s = np.zeros(n)
    for j in range(k):
        d = _lowess_offset(pos, pos, lo, half, j)
        s = np.where(_lowess_weight(delta, lo + j, d, safe_h) > 0, np.maximum(s, np.abs(d)), s)
    safe_s = np.where(s > 0, s, 1.0)
    every = np.arange(n)
    value, ok, m, distinct = _lowess_solve_at(y, delta, at, every, safe_h, safe_s, degree)
    fit = np.where(ok & (m - 1 >= degree), value, np.nan)
    # with no more distinct weighing positions than coefficients the exact fit interpolates
    # them, so at the sample's own position it is the degree 0 fit there, which the rotations
    # of every row lose as the positions close in (ADR 0735); positions, not v, which can
    # underflow to 0 (ADR 0738)
    few = np.flatnonzero(distinct - 1 <= degree)
    if few.size:
        r0, b0 = _lowess_own_at(y, delta, at, few, safe_h[few])
        fit[few[r0 > 0]] = b0[r0 > 0] / r0[r0 > 0]
    # m distinct weighing positions fix a degree of m - 1 at most, and a pivot rounded to 0 drops
    # the degree: the lower degrees, rarely needed, are fitted where they are
    todo = np.isnan(fit)
    for g in range(degree - 1, -1, -1):
        idx = np.flatnonzero(todo)
        if idx.size == 0:
            break
        value, ok = _lowess_solve_at(y, delta, at, idx, safe_h[idx], safe_s[idx], g)[:2]
        good = ok & (m[idx] - 1 >= g)
        fit[idx[good]] = value[good]
        todo[idx[good]] = False
    # none weighs, or every pivot rounded to 0: the sample itself
    return np.where(todo, y, fit)


def _lowess_offset(
    pos: NDArray[np.float64],
    here: NDArray[np.float64],
    lo: NDArray[np.int64],
    half: NDArray[np.bool_],
    j: int,
) -> NDArray[np.float64]:
    """The offsets ``p[lo + j] - p[i]`` of the samples at ``here`` whose windows start at ``lo``,
    at half scale where the window's width overflows (ADR 0733)."""
    with np.errstate(over="ignore"):
        out = np.where(half, 0.5 * pos[lo + j] - 0.5 * here, pos[lo + j] - here)
    return np.asarray(out, dtype=np.float64)


def _lowess_weight(
    delta: NDArray[np.float64],
    at_j: NDArray[np.int64],
    d: NDArray[np.float64],
    safe_h: NDArray[np.float64],
) -> NDArray[np.float64]:
    """The weights ``delta (1 - (|d|/h)^3)^3`` of the rows ``at_j``."""
    q = np.abs(d) / safe_h
    t = 1.0 - q * q * q
    return np.asarray(delta[at_j] * (t * t * t), dtype=np.float64)


def _lowess_solve_at(
    y: NDArray[np.float64],
    delta: NDArray[np.float64],
    at: _LowessAt,
    idx: NDArray[np.int64],
    safe_h: NDArray[np.float64],
    safe_s: NDArray[np.float64],
    g: int,
) -> tuple[
    NDArray[np.float64],
    NDArray[np.bool_],
    NDArray[np.int64],
    NDArray[np.int64],
]:
    """The degree ``g`` fits at the samples ``idx``, columns ``(v, ..., v^g, 1)`` (ADR 0737),
    whether every pivot is nonzero, and the distinct ``v`` and the distinct positions that weigh
    (ADR 0738)."""
    pos, k, every_lo, every_half = at
    here_p, lo, half = pos[idx], every_lo[idx], every_half[idx]
    n = idx.size
    cols = g + 1
    r = [[np.zeros(n) for _ in range(cols)] for _ in range(cols)]
    b = [np.zeros(n) for _ in range(cols)]
    m = np.zeros(n, dtype=np.int64)
    last = np.full(n, np.nan)
    distinct = np.zeros(n, dtype=np.int64)
    last_p = np.full(n, np.nan)
    for j in range(k):
        at_j = lo + j
        d = _lowess_offset(pos, here_p, lo, half, j)
        w = _lowess_weight(delta, at_j, d, safe_h)
        # a row of weight 0 is 0; its offset over s, which can overflow, is not taken
        v = np.divide(d, safe_s, out=np.zeros_like(d), where=w > 0)
        m += (w > 0) & (v != last)
        last = np.where(w > 0, v, last)
        p_j = pos[at_j]
        distinct += (w > 0) & (p_j != last_p)
        last_p = np.where(w > 0, p_j, last_p)
        root = np.sqrt(w)
        row = [root * v]
        for _ in range(1, g):
            row.append(row[-1] * v)
        row = [*row[:g], root]
        xb = root * y[at_j]
        for p in range(cols):
            r[p][p], c, sn = _givens(r[p][p], row[p])
            for u in range(p + 1, cols):
                r[p][u], row[u] = c * r[p][u] + sn * row[u], c * row[u] - sn * r[p][u]
            b[p], xb = c * b[p] + sn * xb, c * xb - sn * b[p]
    ok = np.ones(n, dtype=bool)
    for p in range(cols):
        ok &= r[p][p] != 0
    value = b[g] / np.where(r[g][g] != 0, r[g][g], 1.0)
    return value, ok, m, distinct


def _lowess_own_at(
    y: NDArray[np.float64],
    delta: NDArray[np.float64],
    at: _LowessAt,
    idx: NDArray[np.int64],
    safe_h: NDArray[np.float64],
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """The rows at the samples' own positions rotated alone, ``(r0, b0)``, for the samples
    ``idx`` (ADRs 0735, 0738)."""
    pos, k, every_lo, every_half = at
    here_p, lo, half = pos[idx], every_lo[idx], every_half[idx]
    r0 = np.zeros(idx.size)
    b0 = np.zeros(idx.size)
    for j in range(k):
        at_j = lo + j
        w = _lowess_weight(delta, at_j, _lowess_offset(pos, here_p, lo, half, j), safe_h)
        here = np.where(pos[at_j] == here_p, np.sqrt(w), 0.0)
        r0, c, sn = _givens(r0, here)
        b0 = c * b0 + sn * (here * y[at_j])
    return r0, b0


def _givens(
    a: NDArray[np.float64], b: NDArray[np.float64]
) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64]]:
    """``sqrt(a² + b²)`` and the rotation ``(c, s)`` taking ``(a, b)`` to it, ``(1, 0)`` where both
    are 0. Not ``hypot``: LOWESS's scaled entries square without overflow or underflow, and the
    plain form is faster and the same in both languages (ADR 0730)."""
    r = np.sqrt(a * a + b * b)
    some = r > 0
    c = np.divide(a, r, out=np.ones_like(r), where=some)
    return r, c, np.divide(b, r, out=np.zeros_like(r), where=some)


@dataclass(frozen=True, eq=False)
class CfarDetection:
    """A CFAR detector's threshold for every cell, and the indices of the cells above theirs, in
    order (ADR 0697)."""

    thresholds: NDArray[np.float64]
    detections: NDArray[np.int64]


def _cfar_power(
    power: ArrayLike, guard: int, train: int, pfa: float
) -> tuple[NDArray[np.float64], int, int, float]:
    """A CFAR detector's checked power, ``guard``, ``train`` and ``pfa`` (conventions:
    Cell-averaging CFAR)."""
    g = count(guard, "guard")
    t = count(train, "train")
    if t < 1:
        raise ValueError("train must be at least 1")
    p = real(pfa, "pfa")
    if not 0 < p < 1:
        raise ValueError("pfa must be in (0, 1)")
    x = _vector(power, "power")
    if np.iscomplexobj(x):
        raise ValueError("power must be real")
    if not np.all(np.isfinite(x)):
        raise ValueError("power must be finite")
    if np.any(x < 0):
        raise ValueError("power must be non-negative")
    if x.size < 2 * (g + t) + 1:
        raise ValueError("power must have at least 2 (guard + train) + 1 cells")
    return np.asarray(x, dtype=np.float64), g, t, p


def _cfar_exponents(top: NDArray[np.float64]) -> NDArray[np.int64]:
    """The power-of-2 scale ``e`` of training cells whose largest is ``top``: its exponent past
    ``2^±200``, else 0, so no training sum overflows or loses its bits (ADRs 0697, 0965)."""
    e = np.frexp(top)[1].astype(np.int64) - 1
    e[(top == 0) | (np.abs(e) <= 200)] = 0
    return e


def _cfar_exponent(cells: NDArray[np.float64]) -> int:
    """The power-of-2 scale ``e`` of one window's or one side's training cells (ADR 0965)."""
    return int(_cfar_exponents(np.array([np.max(cells) if cells.size else 0.0]))[0])


def _cfar_scale_back(
    k: NDArray[np.float64], s: NDArray[np.float64], e: int | NDArray[np.int64]
) -> NDArray[np.float64]:
    """Thresholds ``k s 2^e`` from multipliers ``k`` and training sums ``s`` taken at the scale
    ``2^-e``: both exponents join ``e``, so a product past the doubles at that scale is finite
    where the threshold is, and a subnormal sum is not rounded there (ADRs 0706, 0708)."""
    m, j = np.frexp(k)
    ms, js = np.frexp(s)
    # a threshold past the doubles is +inf, without a warning (ADR 0964)
    with np.errstate(over="ignore"):
        return np.asarray(np.ldexp(m * ms, j + js + e), dtype=np.float64)


def _cfar_above(
    x: NDArray[np.float64],
    k: NDArray[np.float64],
    s: NDArray[np.float64],
    e: int | NDArray[np.int64],
) -> NDArray[np.bool_]:
    """Whether each cell ``x`` is above ``m m_S 2^(j + j_S + e)``, the threshold before it is
    rounded to the doubles, compared exactly (ADR 0965)."""
    m, j = np.frexp(k)
    ms, js = np.frexp(s)
    mx, jx = np.frexp(x)
    # m m_S is in [1/4, 1) (0 for a 0 sum) and mx in [1/2, 1) (0 for a 0 cell): two binades
    # apart decides, and inside that the shifted mantissa is exact
    d = np.clip(jx.astype(np.int64) - j - js - e, -3, 3)
    return np.asarray(np.ldexp(mx, d) > m * ms)


def ca_cfar(power: ArrayLike, guard: int, train: int, pfa: float) -> CfarDetection:
    """Cell-averaging CFAR: each cell's threshold is ``expm1(-ln(pfa) / N)`` times the sum of its
    ``N`` training cells, up to ``train`` on each side beyond ``guard`` guard cells, those inside
    the record (conventions: Cell-averaging CFAR; ADR 0697)."""
    y, g, t, p = _cfar_power(power, guard, train, pfa)
    size = y.size
    k = np.empty(size)
    sums = np.empty(size)
    e = np.empty(size, dtype=np.int64)
    for n in range(size):
        left = y[max(n - g - t, 0) : max(n - g, 0)]
        right = y[n + g + 1 : n + g + t + 1]
        try:
            k[n] = math.expm1(-math.log(p) / (left.size + right.size))
        except OverflowError:
            raise ValueError(
                "pfa is too small: the threshold multiplier passes the doubles"
            ) from None
        # each side in order, as ca_cfar_2d sums its rectangles (ADR 0704), at the scale of
        # this cell's own training cells (ADR 0965)
        e[n] = _cfar_exponent(np.concatenate((left, right)))
        sums[n] = _sum_in_order(np.ldexp(left, -e[n])) + _sum_in_order(np.ldexp(right, -e[n]))
    detections = np.flatnonzero(_cfar_above(y, k, sums, e)).astype(np.int64)
    return CfarDetection(_cfar_scale_back(k, sums, e), detections)


def _sum_in_order(v: NDArray[np.float64]) -> float:
    """The sum of ``v`` taken first to last."""
    return float(np.cumsum(v)[-1]) if v.size else 0.0


@dataclass(frozen=True, eq=False)
class CfarDetection2D:
    """A two-dimensional CFAR detector's threshold for every cell, rows by columns, and the
    ``(row, column)`` pairs of the cells above theirs, shape ``(k, 2)``, in row-major order
    (ADR 0704)."""

    thresholds: NDArray[np.float64]
    detections: NDArray[np.int64]


def _pair(value: tuple[int, int], what: str) -> tuple[int, int]:
    """A pair of non-negative integers ``(rows, columns)``, as a sequence or an array."""
    try:
        items = [] if isinstance(value, str | bytes) else list(value)
    except TypeError:
        items = []
    if len(items) != 2:
        raise ValueError(f"{what} must be a pair (rows, columns)")
    return count(items[0], what), count(items[1], what)


def _cfar_map(
    power: ArrayLike, guard: tuple[int, int], train: tuple[int, int], pfa: float
) -> tuple[NDArray[np.float64], tuple[int, int], tuple[int, int], float]:
    """Checked 2-D CFAR power, ``guard``, ``train`` and ``pfa`` (conventions: Two-dimensional
    cell-averaging CFAR)."""
    gr, gc = _pair(guard, "guard")
    tr, tc = _pair(train, "train")
    if tr == 0 and tc == 0:
        raise ValueError("train must not be (0, 0)")
    p = real(pfa, "pfa")
    if not 0 < p < 1:
        raise ValueError("pfa must be in (0, 1)")
    a = np.asarray(power)
    if a.ndim != 2:
        raise ValueError("power must be a 2-D array")
    if np.iscomplexobj(a):
        raise ValueError("power must be real")
    x = real_values(a, "power")
    if not np.all(np.isfinite(x)):
        raise ValueError("power must be finite")
    if np.any(x < 0):
        raise ValueError("power must be non-negative")
    rows, cols = x.shape
    if rows < 2 * (gr + tr) + 1 or cols < 2 * (gc + tc) + 1:
        raise ValueError(
            "power must have at least 2 (guard + train) + 1 rows and as many columns, each way"
        )
    return x, (gr, gc), (tr, tc), p


def ca_cfar_2d(
    power: ArrayLike, guard: tuple[int, int], train: tuple[int, int], pfa: float
) -> CfarDetection2D:
    """Two-dimensional cell-averaging CFAR: each cell's threshold is ``expm1(-ln(pfa) / N)``
    times the sum of its ``N`` training cells, a window of ``guard + train`` cells a side, rows
    and columns, with the ``guard`` rectangle round the cell cut out, those inside the map
    (conventions: Two-dimensional cell-averaging CFAR; ADR 0704)."""
    y, (gr, gc), (tr, tc), p = _cfar_map(power, guard, train, pfa)
    rows, cols = y.shape
    pr, pc = gr + tr, gc + tc
    # rectangles as (first row, rows, first column, columns) from the cell: the rows above the
    # guard rows and below, across the window, then the guard rows left and right of the guard
    parts = [
        (-pr, tr, -pc, 2 * pc + 1),
        (gr + 1, tr, -pc, 2 * pc + 1),
        (-gr, 2 * gr + 1, -pc, tc),
        (-gr, 2 * gr + 1, gc + 1, tc),
    ]

    def boxes(z: NDArray[np.float64], e: NDArray[np.int64]) -> NDArray[np.float64]:
        padded = np.pad(z, ((pr, pr), (pc, pc)))
        total = np.zeros((rows, cols))
        for r0, h, c0, w in parts:
            # each rectangle in row-major order, so one row sums as ca_cfar does
            part = np.zeros((rows, cols))
            for a in range(r0 + pr, r0 + pr + h):
                for b in range(c0 + pc, c0 + pc + w):
                    part += np.ldexp(padded[a : a + rows, b : b + cols], -e)
            total += part
        return total

    # each cell's training cells at the scale of their own largest (ADR 0965)
    padded = np.pad(y, ((pr, pr), (pc, pc)))
    top = np.zeros((rows, cols))
    for r0, h, c0, w in parts:
        for a in range(r0 + pr, r0 + pr + h):
            for b in range(c0 + pc, c0 + pc + w):
                top = np.maximum(top, padded[a : a + rows, b : b + cols])
    e = _cfar_exponents(top)
    sums = boxes(y, e)
    ones = np.ones((rows, cols))
    counts = boxes(ones, np.zeros((rows, cols), dtype=np.int64)).astype(np.int64)
    k = np.empty((rows, cols))
    for n in np.unique(counts):
        try:
            k[counts == n] = math.expm1(-math.log(p) / int(n))
        except OverflowError:
            raise ValueError(
                "pfa is too small: the threshold multiplier passes the doubles"
            ) from None
    detections = np.argwhere(_cfar_above(y, k, sums, e)).astype(np.int64).reshape(-1, 2)
    return CfarDetection2D(_cfar_scale_back(k, sums, e), detections)


_DOUBLE_MAX = float(np.finfo(np.float64).max)


def _cfar_bisect(over: Callable[[float], bool]) -> float:
    """The CFAR multiplier where ``over`` turns true, by bisection (conventions:
    Ordered-statistic CFAR)."""
    lo, hi = 0.0, 1.0
    while not over(hi):
        if hi == _DOUBLE_MAX:
            raise ValueError("pfa is too small: the threshold multiplier passes the doubles")
        # past 2^1023 the last step is to the largest double (ADR 0707)
        lo, hi = hi, min(2 * hi, _DOUBLE_MAX)
    while True:
        mid = lo + (hi - lo) / 2
        if mid <= lo or mid >= hi:
            return hi
        if over(mid):
            hi = mid
        else:
            lo = mid


def _os_multiplier(cells: int, k: int, target: float) -> float:
    """The ``alpha`` with ``sum(log1p(alpha / (cells - i)) for i < k) = target`` (conventions:
    Ordered-statistic CFAR); the terms are added first to last."""

    def over(a: float) -> bool:
        total = 0.0
        for i in range(k):
            total += math.log1p(a / (cells - i))
        return total > target

    return _cfar_bisect(over)


def os_cfar(power: ArrayLike, guard: int, train: int, rank: int, pfa: float) -> CfarDetection:
    """Ordered-statistic CFAR: each cell's threshold is ``alpha`` times the ``k``-th smallest of
    its ``N`` training cells, ``k = ceil(rank N / (2 train))``, with ``alpha`` set so that
    exponential noise crosses it with probability ``pfa`` (conventions: Ordered-statistic CFAR;
    ADR 0699)."""
    y, g, t, p = _cfar_power(power, guard, train, pfa)
    r = count(rank, "rank")
    if not 1 <= r <= 2 * t:
        raise ValueError("rank must be in [1, 2 train]")
    size = y.size
    target = -math.log(p)
    multipliers: dict[int, tuple[int, float]] = {}
    alphas = np.empty(size)
    ordered = np.empty(size)
    for n in range(size):
        cells = np.concatenate((y[max(n - g - t, 0) : max(n - g, 0)], y[n + g + 1 : n + g + t + 1]))
        big_n = cells.size
        if big_n not in multipliers:
            k = -(-r * big_n // (2 * t))
            multipliers[big_n] = (k, _os_multiplier(big_n, k, target))
        k, alphas[n] = multipliers[big_n]
        ordered[n] = float(np.partition(cells, k - 1)[k - 1])
    # the k-th cell unscaled, as order does not depend on scale, and compared exactly (ADR 0965)
    detections = np.flatnonzero(_cfar_above(y, alphas, ordered, 0)).astype(np.int64)
    return CfarDetection(_cfar_scale_back(alphas, ordered, 0), detections)


def os_cfar_2d(
    power: ArrayLike, guard: tuple[int, int], train: tuple[int, int], rank: int, pfa: float
) -> CfarDetection2D:
    """Two-dimensional ordered-statistic CFAR: each cell's threshold is ``alpha`` times the
    ``k``-th smallest of its ``N`` training cells, those of :func:`ca_cfar_2d`, with
    ``k = ceil(rank N / N_full)`` and ``alpha`` as in :func:`os_cfar` (conventions:
    Two-dimensional ordered-statistic CFAR; ADR 0705)."""
    y, (gr, gc), (tr, tc), p = _cfar_map(power, guard, train, pfa)
    rows, cols = y.shape
    pr, pc = gr + tr, gc + tc
    full = (2 * pr + 1) * (2 * pc + 1) - (2 * gr + 1) * (2 * gc + 1)
    r = count(rank, "rank")
    if not 1 <= r <= full:
        raise ValueError("rank must be in [1, N_full], the training cells of a full window")
    mask = np.ones((2 * pr + 1, 2 * pc + 1), dtype=bool)
    mask[tr : tr + 2 * gr + 1, tc : tc + 2 * gc + 1] = False
    # cells outside the map are NaN, which sorts after every number
    padded = np.pad(y, ((pr, pr), (pc, pc)), constant_values=np.nan)
    windows = np.lib.stride_tricks.sliding_window_view(padded, mask.shape)
    target = -math.log(p)
    multipliers: dict[int, tuple[int, float]] = {}
    alpha_map = np.empty((rows, cols))
    kth = np.empty((rows, cols))
    # columns go in blocks of about 2^16 cells, so memory does not grow as cols x N_full
    block = max(1, 2**16 // full)
    for i in range(rows):
        for c in range(0, cols, block):
            cells = windows[i][c : c + block][:, mask]
            ordered = np.sort(cells, axis=1)
            counts = np.sum(~np.isnan(cells), axis=1)
            ks = np.empty(counts.size, dtype=np.int64)
            alphas = np.empty(counts.size)
            for big_n in np.unique(counts):
                n = int(big_n)
                if n not in multipliers:
                    k = -(-r * n // full)
                    multipliers[n] = (k, _os_multiplier(n, k, target))
                ks[counts == big_n], alphas[counts == big_n] = multipliers[n]
            alpha_map[i, c : c + block] = alphas
            kth[i, c : c + block] = ordered[np.arange(counts.size), ks - 1]
    # the k-th cell unscaled and compared exactly, as in os_cfar (ADR 0965)
    detections = np.argwhere(_cfar_above(y, alpha_map, kth, 0)).astype(np.int64).reshape(-1, 2)
    return CfarDetection2D(_cfar_scale_back(alpha_map, kth, 0), detections)


def _log_or_minus_inf(x: float) -> float:
    """``log x``, and -inf at 0 (a ratio whose divisor passed the doubles, ADR 0963), as C#'s
    ``Math.Log`` gives."""
    return math.log(x) if x > 0 else -math.inf


def _go_so_log_pfa(p: int, q: int, a: float, greatest: bool) -> float:
    """The log of greatest-of or smallest-of CFAR's false-alarm probability with ``p`` and
    ``q`` training cells a side and multiplier ``a`` (conventions: Greatest-of and smallest-of
    CFAR)."""
    parts = []
    for u, v in ((p, q), (q, p)):
        t = -u * math.log1p((v + a) / u)
        if greatest:
            for j in range(1, v + 1):
                t += _log_or_minus_inf((u + j - 1) * v / (j * (u + v + a)))
            total, step, j = 1.0, 0.0, v
            while True:
                j += 1
                step += _log_or_minus_inf((u + j - 1) * v / (j * (u + v + a)))
                grown = total + math.exp(step)
                if grown == total:
                    break
                total = grown
            parts.append(t + math.log(total))
        else:
            logs = [t]
            for j in range(1, v):
                t += _log_or_minus_inf((u + j - 1) * v / (j * (u + v + a)))
                logs.append(t)
            top = max(logs)
            total = 0.0
            for x in logs:
                total += math.exp(x - top)
            parts.append(top + math.log(total))
    big, small = max(parts), min(parts)
    return big + math.log1p(math.exp(small - big))


def _go_so_multiplier(p: int, q: int, log_pfa: float, greatest: bool) -> float:
    """The multiplier of greatest-of or smallest-of CFAR (conventions: Greatest-of and
    smallest-of CFAR)."""
    return _cfar_bisect(lambda a: _go_so_log_pfa(p, q, a, greatest) < log_pfa)


def _go_so_cfar(
    power: ArrayLike, guard: int, train: int, pfa: float, greatest: bool
) -> CfarDetection:
    y, g, t, p = _cfar_power(power, guard, train, pfa)
    size = y.size
    log_pfa = math.log(p)
    multipliers: dict[tuple[int, int], float] = {}
    alphas = np.empty(size)
    values = np.empty(size)
    e = np.empty(size, dtype=np.int64)
    for n in range(size):
        left = y[max(n - g - t, 0) : max(n - g, 0)]
        right = y[n + g + 1 : n + g + t + 1]
        key = (min(left.size, right.size), max(left.size, right.size))
        if key not in multipliers:
            if key[0] == 0:
                try:
                    multipliers[key] = math.expm1(-log_pfa / key[1])
                except OverflowError:
                    raise ValueError(
                        "pfa is too small: the threshold multiplier passes the doubles"
                    ) from None
            else:
                multipliers[key] = _go_so_multiplier(key[0], key[1], log_pfa, greatest)
        alphas[n] = multipliers[key]
        # each side at the scale of its own largest cell, so a small side's mean is kept beside a
        # far larger one (ADR 0965)
        el, er = _cfar_exponent(left), _cfar_exponent(right)
        sl, sr = _sum_in_order(np.ldexp(left, -el)), _sum_in_order(np.ldexp(right, -er))
        if key[0] == 0:
            values[n], e[n] = (sl, el) if left.size else (sr, er)
        else:
            ml, mr = sl / left.size, sr / right.size
            # the right side where its mean is the greater (greatest-of) or the smaller
            # (smallest-of); at a tie the two are the same number
            if greatest:
                right_wins = _cfar_greater(mr, er, ml, el)
            else:
                right_wins = _cfar_greater(ml, el, mr, er)
            values[n], e[n] = (mr, er) if right_wins else (ml, el)
    detections = np.flatnonzero(_cfar_above(y, alphas, values, e)).astype(np.int64)
    return CfarDetection(_cfar_scale_back(alphas, values, e), detections)


def _cfar_greater(a: float, ea: int, b: float, eb: int) -> bool:
    """Whether ``a 2^ea > b 2^eb``, exactly, for ``a, b >= 0`` (ADR 0965)."""
    if a == 0 or b == 0:
        return a > b
    (ma, ja), (mb, jb) = math.frexp(a), math.frexp(b)
    return (ja + ea, ma) > (jb + eb, mb)


def go_cfar(power: ArrayLike, guard: int, train: int, pfa: float) -> CfarDetection:
    """Greatest-of CFAR: each cell's threshold is ``alpha`` times the greater of its two sides'
    mean training power, with ``alpha`` set so that exponential noise crosses it with probability
    ``pfa``; a cell with one side uses cell-averaging CFAR's threshold (conventions: Greatest-of
    and smallest-of CFAR; ADR 0700)."""
    return _go_so_cfar(power, guard, train, pfa, True)


def so_cfar(power: ArrayLike, guard: int, train: int, pfa: float) -> CfarDetection:
    """Smallest-of CFAR: each cell's threshold is ``alpha`` times the smaller of its two sides'
    mean training power, with ``alpha`` set so that exponential noise crosses it with probability
    ``pfa``; a cell with one side uses cell-averaging CFAR's threshold (conventions: Greatest-of
    and smallest-of CFAR; ADR 0700)."""
    return _go_so_cfar(power, guard, train, pfa, False)


def dc_blocker(samples: ArrayLike, pole: float) -> NDArray[np.complex128] | NDArray[np.float64]:
    """The one-pole, one-zero DC blocker ``y[n] = (x[n] - x[n-1]) + pole y[n-1]`` from rest
    (conventions: DC blocker; ADR 0236)."""
    p = real(pole, "pole")
    if not 0 <= p < 1:
        raise ValueError("pole must be in [0, 1)")
    x = _vector(samples, "samples")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    y: NDArray[Any] = np.empty_like(x)
    xp = x.dtype.type(0)
    yp = x.dtype.type(0)
    for n in range(x.size):
        yp = (x[n] - xp) + p * yp
        xp = x[n]
        y[n] = yp
    return y


_SVF_OUTPUTS = ("lowpass", "bandpass", "highpass", "notch")


def _svf_run(v: list[float], gs: list[float], k: float, output: str) -> NDArray[np.float64]:
    ic1 = ic2 = 0.0
    out = []
    for x, g in zip(v, gs, strict=True):
        a1 = 1 / (1 + g * (g + k))
        a2 = g * a1
        a3 = g * a2
        v3 = x - ic2
        v1 = a1 * ic1 + a2 * v3
        v2 = ic2 + a2 * ic1 + a3 * v3
        ic1 = 2 * v1 - ic1
        ic2 = 2 * v2 - ic2
        if output == "lowpass":
            out.append(v2)
        elif output == "bandpass":
            out.append(v1)
        elif output == "highpass":
            out.append(x - k * v1 - v2)
        else:
            out.append(x - k * v1)
    return np.array(out, dtype=np.float64)


def svf(
    samples: ArrayLike, cutoff: float, q: float, sample_rate: float, *, output: str = "lowpass"
) -> NDArray[np.complex128] | NDArray[np.float64]:
    """Trapezoidal state-variable filter with low-pass, band-pass, high-pass or notch output
    (conventions: State-variable filter; ADR 0279)."""
    fs = real(sample_rate, "sample_rate")
    if not fs > 0:
        raise ValueError("sample_rate must be positive")
    fc = real(cutoff, "cutoff")
    if not 0 < fc < fs / 2:
        raise ValueError("cutoff must be in (0, sample_rate / 2)")
    qq = real(q, "q")
    if not qq > 0:
        raise ValueError("q must be positive")
    if output not in _SVF_OUTPUTS:
        raise ValueError('output must be "lowpass", "bandpass", "highpass" or "notch"')
    x = _vector(samples, "samples")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    g = math.tan(math.pi * (fc / fs))  # fc/fs first: pi fc can overflow or be subnormal
    k = 1 / qq
    if np.iscomplexobj(x):
        yc: NDArray[Any] = _svf_run(x.real.tolist(), [g] * x.size, k, output) + 1j * _svf_run(
            x.imag.tolist(), [g] * x.size, k, output
        )
        return yc
    return _svf_run(np.asarray(x, dtype=np.float64).tolist(), [g] * x.size, k, output)


def auto_wah(
    samples: ArrayLike,
    low: float,
    high: float,
    q: float,
    attack: float,
    release: float,
    sample_rate: float,
    mix: float,
) -> NDArray[np.complex128] | NDArray[np.float64]:
    """The state-variable band-pass, unity peak, with its cutoff moved from ``low`` to ``high``
    by the envelope, mixed with the dry signal (conventions: Auto-wah; ADR 0280)."""
    fs = real(sample_rate, "sample_rate")
    if not fs > 0:
        raise ValueError("sample_rate must be positive")
    lo = real(low, "low")
    hi = real(high, "high")
    if not 0 < lo <= hi < fs / 2:
        raise ValueError("need 0 < low <= high < sample_rate / 2")
    qq = real(q, "q")
    if not qq > 0:
        raise ValueError("q must be positive")
    m = real(mix, "mix")
    if not 0 <= m <= 1:
        raise ValueError("mix must be in [0, 1]")
    x = _vector(samples, "samples")
    e = envelope_follower(x, attack, release)
    k = 1 / qq
    # fc/fs first: pi fc can overflow or round to a subnormal.
    gs = [math.tan(math.pi * ((lo + (hi - lo) * min(v, 1.0)) / fs)) for v in e.tolist()]
    if np.iscomplexobj(x):
        wet: NDArray[Any] = k * _svf_run(x.real.tolist(), gs, k, "bandpass") + 1j * (
            k * _svf_run(x.imag.tolist(), gs, k, "bandpass")
        )
    else:
        wet = k * _svf_run(np.asarray(x, dtype=np.float64).tolist(), gs, k, "bandpass")
    return _dry_wet(x, wet, m)


def de_esser(
    samples: ArrayLike,
    cutoff: float,
    q: float,
    threshold_db: float,
    ratio: float,
    attack: float,
    release: float,
    sample_rate: float,
) -> NDArray[np.float64]:
    """Turn the signal down while its band around ``cutoff`` is loud: the sidechain compressor
    keyed on the unity-peak state-variable band-pass (conventions: De-esser; ADR 0286)."""
    x = _mono(samples)
    bp = svf(x, cutoff, q, sample_rate, output="bandpass")
    key = (1 / float(q)) * np.asarray(bp, dtype=np.float64)
    return np.asarray(duck(x, key, threshold_db, ratio, attack, release), dtype=np.float64)


def two_band_compress(
    samples: ArrayLike,
    order: int,
    cutoff: float,
    sample_rate: float,
    low_threshold_db: float,
    low_ratio: float,
    high_threshold_db: float,
    high_ratio: float,
    attack: float,
    release: float,
) -> NDArray[np.float64]:
    """Split real samples with a Linkwitz-Riley crossover, compress each band with its own
    threshold and ratio, and sum them (conventions: Two-band compressor; ADR 0287)."""
    b = crossover_split(samples, order, cutoff, sample_rate)
    lo = compress(b.low, low_threshold_db, low_ratio, attack, release)
    hi = compress(b.high, high_threshold_db, high_ratio, attack, release)
    y: NDArray[np.float64] = np.asarray(lo, dtype=np.float64) + np.asarray(hi, dtype=np.float64)
    return y


def exciter(
    samples: ArrayLike,
    order: int,
    cutoff: float,
    sample_rate: float,
    drive: float,
    mix: float,
) -> NDArray[np.float64]:
    """Add soft-clipped harmonics of the band above ``cutoff`` to real samples (conventions:
    Harmonic exciter; ADR 0288)."""
    dr = real(drive, "drive")
    if not 0 < dr < math.inf:
        raise ValueError("drive must be finite and positive")
    m = real(mix, "mix")
    if not 0 <= m <= 1:
        raise ValueError("mix must be in [0, 1]")
    b = crossover_split(samples, order, cutoff, sample_rate)
    x = _mono(samples)
    y: NDArray[np.float64] = np.asarray(x, dtype=np.float64) + m * (soft_clip(dr * b.high) / dr)
    return y


def octave_up(samples: ArrayLike, pole: float, mix: float) -> NDArray[np.float64]:
    """Full-wave rectify real samples, block the DC, and blend with the dry signal (conventions:
    Octave-up effect; ADR 0289)."""
    m = real(mix, "mix")
    if not 0 <= m <= 1:
        raise ValueError("mix must be in [0, 1]")
    x = _mono(samples)
    wet = np.asarray(dc_blocker(np.abs(x), pole), dtype=np.float64)
    y: NDArray[np.float64] = _dry_wet(x, wet, m)
    return y


def bass_enhancer(
    samples: ArrayLike,
    order: int,
    cutoff: float,
    sample_rate: float,
    drive: float,
    mix: float,
) -> NDArray[np.float64]:
    """Add the harmonics that soft clipping the band below ``cutoff`` makes above it (conventions:
    Bass enhancer; ADR 0290)."""
    dr = real(drive, "drive")
    if not 0 < dr < math.inf:
        raise ValueError("drive must be finite and positive")
    m = real(mix, "mix")
    if not 0 <= m <= 1:
        raise ValueError("mix must be in [0, 1]")
    b = crossover_split(samples, order, cutoff, sample_rate)
    c = soft_clip(dr * b.low) / dr
    h = crossover_split(c, order, cutoff, sample_rate).high
    y: NDArray[np.float64] = np.asarray(_mono(samples), dtype=np.float64) + m * h
    return y


def octave_down(samples: ArrayLike, mix: float) -> NDArray[np.float64]:
    """Multiply the rectified samples by a sign that flips at each rising zero crossing, halving
    the frequency, and blend with the dry signal (conventions: Octave-down effect; ADR 0291)."""
    m = real(mix, "mix")
    if not 0 <= m <= 1:
        raise ValueError("mix must be in [0, 1]")
    x = np.asarray(_mono(samples), dtype=np.float64)
    flips = np.concatenate(([0], np.cumsum((x[:-1] < 0) & (x[1:] >= 0))))
    sign = np.where(flips % 2 == 0, 1.0, -1.0)
    y: NDArray[np.float64] = _dry_wet(x, sign * np.abs(x), m)
    return y


def rotary(
    samples: ArrayLike,
    order: int,
    cutoff: float,
    horn_rate: float,
    drum_rate: float,
    delay: float,
    depth: float,
    tremolo_depth: float,
    sample_rate: float,
) -> NDArray[np.float64]:
    """Rotary speaker: the high band through vibrato and tremolo at the horn rate, the low band
    through tremolo at the drum rate, summed (conventions: Rotary-speaker effect; ADR 0292)."""
    b = crossover_split(samples, order, cutoff, sample_rate)
    v = vibrato(b.high, delay, depth, horn_rate, sample_rate)
    horn = np.asarray(tremolo(v, horn_rate, tremolo_depth, sample_rate), dtype=np.float64)
    drum = np.asarray(tremolo(b.low, drum_rate, tremolo_depth, sample_rate), dtype=np.float64)
    y: NDArray[np.float64] = horn + drum
    return y


def vocoder(
    carrier: ArrayLike,
    modulator: ArrayLike,
    bands: int,
    low: float,
    high: float,
    q: float,
    attack: float,
    release: float,
    sample_rate: float,
) -> NDArray[np.float64]:
    """Channel vocoder: each band of ``carrier`` scaled by the envelope of the matching band of
    ``modulator``, summed (conventions: Channel vocoder; ADR 0293)."""
    nb = count(bands, "bands")
    if not 1 <= nb <= 1000:
        raise ValueError("bands must be from 1 to 1000")
    fs = _rate(sample_rate)
    lo = real(low, "low")
    hi = real(high, "high")
    if not 0 < lo < hi < fs / 2:
        raise ValueError("low and high must satisfy 0 < low < high < sample_rate / 2")
    qq = real(q, "q")
    c = _mono(carrier)
    m = _mono(modulator)
    if c.size != m.size:
        raise ValueError("carrier and modulator must have the same length")
    y = np.zeros(c.size)
    for k in range(nb):
        f = lo * (hi / lo) ** ((k + 0.5) / nb)
        cb = np.asarray(svf(c, f, qq, fs, output="bandpass"), dtype=np.float64) * (1 / qq)
        mb = np.asarray(svf(m, f, qq, fs, output="bandpass"), dtype=np.float64) * (1 / qq)
        y += cb * envelope_follower(mb, attack, release)
    return y


def schroeder_reverb(
    samples: ArrayLike,
    combs: Sequence[int],
    comb_gains: ArrayLike,
    allpasses: Sequence[int],
    allpass_gain: float,
    mix: float,
) -> NDArray[np.float64]:
    """Schroeder reverberator: the mean of parallel feedback combs through series all-passes,
    blended with the dry signal (conventions: Schroeder reverberator; ADR 0295)."""
    cd = [count(d, "combs") for d in combs]
    if not 1 <= len(cd) <= 64:
        raise ValueError("combs must hold 1 to 64 delays")
    g = reals(comb_gains, "comb_gains")
    if g.ndim != 1 or g.size != len(cd):
        raise ValueError("comb_gains must hold one gain per comb")
    ad = [count(d, "allpasses") for d in allpasses]
    if len(ad) > 64:
        raise ValueError("allpasses must hold at most 64 delays")
    m = real(mix, "mix")
    if not 0 <= m <= 1:
        raise ValueError("mix must be in [0, 1]")
    x = _mono(samples)
    w = np.zeros(x.size)
    for d, gk in zip(cd, g, strict=True):
        w += np.asarray(comb_filter(x, d, float(gk), feedback=True), dtype=np.float64)
    w /= len(cd)
    for d in ad:
        w = np.asarray(allpass_comb(w, d, allpass_gain), dtype=np.float64)
    y: NDArray[np.float64] = _dry_wet(x, w, m)
    return y


def lowpass_feedback_comb(
    samples: ArrayLike, delay: int, feedback: float, damping: float
) -> NDArray[np.float64]:
    """Feedback comb whose loop runs through a one-pole low-pass, so treble decays faster
    (conventions: Damped feedback comb; ADR 0297)."""
    d = count(delay, "delay")
    if d < 1:
        raise ValueError("delay must be at least 1")
    g = real(feedback, "feedback")
    if not abs(g) < 1:
        raise ValueError("feedback must satisfy |feedback| < 1")
    a = real(damping, "damping")
    if not 0 <= a < 1:
        raise ValueError("damping must be in [0, 1)")
    x = _mono(samples)
    y = np.empty_like(x)
    f = 0.0
    for n in range(x.size):
        f = (1 - a) * (y[n - d] if n >= d else 0.0) + a * f
        y[n] = x[n] + g * f
    return y


def reverse_delay(samples: ArrayLike, block: int, mix: float) -> NDArray[np.float64]:
    """Play each ``block``-sample stretch backwards one block late, blended with the dry signal
    (conventions: Reverse delay; ADR 0298)."""
    b = count(block, "block")
    if b < 1:
        raise ValueError("block must be at least 1")
    m = real(mix, "mix")
    if not 0 <= m <= 1:
        raise ValueError("mix must be in [0, 1]")
    x = _mono(samples)
    b = min(b, x.size)  # a longer block is all in block 0 too; keeps b in int64
    n = np.arange(x.size)
    q, r = np.divmod(n, b)
    wet = np.zeros(x.size)
    late = q >= 1
    wet[late] = x[(q[late] - 1) * b + (b - 1 - r[late])]
    y: NDArray[np.float64] = _dry_wet(x, wet, m)
    return y


def stutter(samples: ArrayLike, start: int, length: int, repeats: int) -> NDArray[np.float64]:
    """Play the ``length``-sample slice at ``start`` ``repeats`` times in a row over the input
    (conventions: Stutter; ADR 0299)."""
    s = count(start, "start")
    b = count(length, "length")
    if b < 1:
        raise ValueError("length must be at least 1")
    r = count(repeats, "repeats")
    x = _mono(samples)
    if s >= x.size:
        return x.copy()
    # n - s < size, so a longer slice is never wrapped; the run's end in Python ints
    b = min(b, x.size)
    end = min(s + r * b, x.size)
    n = np.arange(x.size)
    run = (n >= s) & (n < end)
    y = x.copy()
    y[run] = x[s + (n[run] - s) % b]
    return y


def multitap_delay(
    samples: ArrayLike, delays: Sequence[int], gains: ArrayLike
) -> NDArray[np.float64]:
    """The input plus echoes ``gains[k] x[n - delays[k]]``, added in list order (conventions:
    Multi-tap delay; ADR 0300)."""
    ds = [count(d, "delays") for d in delays]
    if not 1 <= len(ds) <= 64:
        raise ValueError("delays must hold 1 to 64 taps")
    if min(ds) < 1:
        raise ValueError("delays must be at least 1")
    g = reals(gains, "gains")
    if g.ndim != 1 or g.size != len(ds):
        raise ValueError("gains must hold one gain per delay")
    if not np.all(np.isfinite(g)):
        raise ValueError("gains must be finite")
    x = _mono(samples)
    y = x.copy()
    for d, gk in zip(ds, g, strict=True):
        if d < x.size:
            y[d:] += gk * x[: x.size - d]
    return y


def karplus_strong(
    excitation: ArrayLike, delay: int, length: int, decay: float
) -> NDArray[np.float64]:
    """Plucked string: the excitation through a ``delay``-sample loop with a two-point average
    (conventions: Karplus-Strong pluck; ADR 0304)."""
    d = count(delay, "delay")
    if d < 1:
        raise ValueError("delay must be at least 1")
    size = count(length, "length")
    if size < 1:
        raise ValueError("length must be at least 1")
    g = real(decay, "decay")
    if not 0 <= g <= 1:
        raise ValueError("decay must be in [0, 1]")
    e = _mono(excitation)
    if e.size > size:
        raise ValueError("excitation must be at most length samples")
    y = np.zeros(size)
    y[: e.size] = e
    for n in range(d, size):
        y[n] += g * ((y[n - d] + (y[n - d - 1] if n > d else 0.0)) * 0.5)
    return y


def comb_filter(
    samples: ArrayLike, delay: int, gain: float, *, feedback: bool = False
) -> NDArray[np.complex128] | NDArray[np.float64]:
    """Feedforward ``y[n] = x[n] + gain x[n - delay]`` or feedback
    ``y[n] = x[n] + gain y[n - delay]`` comb, zero before the start (conventions: Comb filter;
    ADR 0237)."""
    feedback = flag(feedback, "feedback")
    d = count(delay, "delay")
    if d < 1:
        raise ValueError("delay must be at least 1")
    g = real(gain, "gain")
    if feedback and not abs(g) < 1:
        raise ValueError("a feedback comb needs |gain| < 1")
    x = _vector(samples, "samples")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    y: NDArray[Any] = x.copy()
    src = y if feedback else x
    for n in range(d, x.size):
        y[n] = x[n] + g * src[n - d]
    return y


def allpass_comb(
    samples: ArrayLike, delay: int, gain: float
) -> NDArray[np.complex128] | NDArray[np.float64]:
    """Schroeder allpass ``y[n] = -gain x[n] + x[n - delay] + gain y[n - delay]``, zero before
    the start (conventions: Schroeder allpass section; ADR 0240)."""
    d = count(delay, "delay")
    if d < 1:
        raise ValueError("delay must be at least 1")
    g = real(gain, "gain")
    if not abs(g) < 1:
        raise ValueError("gain must satisfy |gain| < 1")
    x = _vector(samples, "samples")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    y: NDArray[Any] = np.empty_like(x)
    for n in range(x.size):
        if n >= d:
            y[n] = -g * x[n] + x[n - d] + g * y[n - d]
        else:
            y[n] = -g * x[n]
    return y


def envelope_follower(samples: ArrayLike, attack: float, release: float) -> NDArray[np.float64]:
    """Peak envelope of ``|x|`` with one-pole ``attack`` and ``release`` coefficients, from rest
    (conventions: Envelope follower; ADR 0238)."""
    a = real(attack, "attack")
    if not 0 <= a < 1:
        raise ValueError("attack must be in [0, 1)")
    r_c = real(release, "release")
    if not 0 <= r_c < 1:
        raise ValueError("release must be in [0, 1)")
    x = _vector(samples, "samples")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    mag = np.abs(x)
    e = np.empty(x.size)
    prev = 0.0
    for n in range(x.size):
        r = float(mag[n])
        c = a if r > prev else r_c
        prev = r + c * (prev - r)
        e[n] = prev
    return e


def transient_shaper(
    samples: ArrayLike, fast: float, slow: float, amount: float
) -> NDArray[np.complex128] | NDArray[np.float64]:
    """Scale each sample by the fast envelope over the slow one, to the power ``amount``
    (conventions: Transient shaper; ADR 0281)."""
    f = real(fast, "fast")
    if not 0 <= f < 1:
        raise ValueError("fast must be in [0, 1)")
    s = real(slow, "slow")
    if not 0 <= s < 1:
        raise ValueError("slow must be in [0, 1)")
    amt = real(amount, "amount")
    x = _vector(samples, "samples")
    ef = envelope_follower(x, f, f)
    es = envelope_follower(x, s, s)
    g = np.ones(x.size)
    live = (ef > 0) & (es > 0)
    g[live] = (ef[live] / es[live]) ** amt
    y: NDArray[Any] = x * g
    return y


def peak_hold(samples: ArrayLike, hold: int, release: float) -> NDArray[np.float64]:
    """Peak of ``|x|`` held for ``hold`` samples, then decaying by ``release`` per sample, from
    rest (conventions: Peak hold; ADR 0243)."""
    h = count(hold, "hold")
    rel = real(release, "release")
    if not 0 <= rel < 1:
        raise ValueError("release must be in [0, 1)")
    x = _vector(samples, "samples")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    mag = np.abs(x)
    y = np.empty(x.size)
    p = 0.0
    c = 0
    for n in range(x.size):
        r = float(mag[n])
        if r >= p:
            p = r
            c = 0
        elif c < h:
            c += 1
        else:
            p = rel * p
            if p < r:
                p = r
        y[n] = p
    return y


def sample_and_hold(
    samples: ArrayLike, period: int, *, offset: int = 0
) -> NDArray[np.complex128] | NDArray[np.float64]:
    """Hold every ``period``-th sample, from ``offset``, at the same rate; zeros before the first
    (conventions: Sample-and-hold; ADR 0245)."""
    p = count(period, "period")
    if p < 1:
        raise ValueError("period must be at least 1")
    o = count(offset, "offset")
    if o >= p:
        raise ValueError("offset must be below period")
    x = _vector(samples, "samples")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    y: NDArray[Any] = np.zeros_like(x)
    for n in range(o, x.size):
        y[n] = x[o + p * ((n - o) // p)]
    return y


def _ramp(t: NDArray[np.float64], shape: str) -> NDArray[np.float64]:
    if shape == "linear":
        return t
    r: NDArray[np.float64] = (1 - np.cos(np.pi * t)) / 2
    return r


def _fade_ramp(length: int, shape: str) -> NDArray[np.float64]:
    return _ramp(np.arange(length) / length, shape)


def crossfade(
    a: ArrayLike, b: ArrayLike, overlap: int, *, shape: str = "linear"
) -> NDArray[np.complex128] | NDArray[np.float64]:
    """Join ``a`` and ``b`` over ``overlap`` shared samples with complementary ramps
    (conventions: Crossfade; ADR 0263)."""
    length = count(overlap, "overlap")
    if shape not in ("linear", "cosine"):
        raise ValueError('shape must be "linear" or "cosine"')
    xa = _vector(a, "a")
    xb = _vector(b, "b")
    if not np.all(np.isfinite(xa)):
        raise ValueError("a must be finite")
    if not np.all(np.isfinite(xb)):
        raise ValueError("b must be finite")
    if length > min(xa.size, xb.size):
        raise ValueError("overlap must be at most the length of each input")
    w = _ramp((np.arange(length) + 1) / (length + 1), shape)
    mid = xa[xa.size - length :] * (1 - w) + xb[:length] * w
    y: NDArray[Any] = np.concatenate([xa[: xa.size - length], mid, xb[length:]])
    return y


def fade(
    samples: ArrayLike, fade_in: int, fade_out: int, *, shape: str = "linear"
) -> NDArray[np.complex128] | NDArray[np.float64]:
    """Ramp the gain up over the first ``fade_in`` samples and down over the last ``fade_out``
    (conventions: Fades; ADR 0262)."""
    li = count(fade_in, "fade_in")
    lo = count(fade_out, "fade_out")
    if shape not in ("linear", "cosine"):
        raise ValueError('shape must be "linear" or "cosine"')
    x = _vector(samples, "samples")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    if li > x.size or lo > x.size:
        raise ValueError("fade_in and fade_out must be at most the number of samples")
    g = np.ones(x.size)
    if li:
        g[:li] *= _fade_ramp(li, shape)
    if lo:
        g[x.size - lo :] *= _fade_ramp(lo, shape)[::-1]
    y: NDArray[Any] = x * g
    return y


def _vibrato_args(
    samples: ArrayLike, delay: float, depth: float, rate: float, sample_rate: float
) -> tuple[NDArray[Any], float, float, float, float]:
    dl = real(delay, "delay")
    if not dl >= 0:
        raise ValueError("delay must be at least 0")
    dp = real(depth, "depth")
    if not 0 <= dp <= dl:
        raise ValueError("depth must be from 0 to delay")
    f = real(rate, "rate")
    fs = real(sample_rate, "sample_rate")
    if not fs > 0:
        raise ValueError("sample_rate must be positive")
    x = _vector(samples, "samples")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    return x, dl, dp, f, fs


def _check_lfo_phase(f: float, fs: float, size: int, phase: float = 0.0) -> None:
    # The phase (2 pi (f/fs)) n + phase is linear in n, so finite at the last sample means finite
    # everywhere (conventions: Ring modulator). f/fs first: n/fs overflows at a subnormal rate and
    # 2 pi f near 2^1023.
    if not math.isfinite(2.0 * math.pi * (f / fs) * max(size - 1, 0) + phase):
        raise ValueError("the oscillator phase (2 pi rate)(n / sample_rate) overflows")


def _vibrato_read(
    x: NDArray[Any], dl: float, dp: float, f: float, fs: float, phase: float
) -> NDArray[Any]:
    _check_lfo_phase(f, fs, x.size, phase)
    n = np.arange(x.size)
    d = dl + dp * np.cos(2.0 * np.pi * (f / fs) * n + phase)
    p = n - d
    i = np.floor(p).astype(np.int64)
    frac = p - i
    zero = np.zeros(1, dtype=x.dtype)
    pad = np.concatenate([zero, x, zero])  # pad[k + 1] = x[k]; x[-1] reads 0
    lo = np.where(i >= 0, pad[np.clip(i, -1, x.size) + 1], 0)
    hi = np.where(i + 1 >= 0, pad[np.clip(i + 1, -1, x.size) + 1], 0)
    if np.iscomplexobj(x):
        re = lo.real * (1 - frac) + hi.real * frac
        im = lo.imag * (1 - frac) + hi.imag * frac
        yc: NDArray[Any] = re + 1j * im
        return yc
    y: NDArray[Any] = lo * (1 - frac) + hi * frac
    return y


def vibrato(
    samples: ArrayLike, delay: float, depth: float, rate: float, sample_rate: float
) -> NDArray[np.complex128] | NDArray[np.float64]:
    """Read through a delay ``delay + depth cos(2 pi rate n / fs)`` samples, linearly
    interpolated, from rest (conventions: Vibrato; ADR 0271)."""
    x, dl, dp, f, fs = _vibrato_args(samples, delay, depth, rate, sample_rate)
    return _vibrato_read(x, dl, dp, f, fs, 0.0)


def _dry_wet(x: NDArray[Any], v: NDArray[Any], m: float) -> NDArray[Any]:
    if np.iscomplexobj(x) or np.iscomplexobj(v):
        x, v = x.astype(np.complex128), v.astype(np.complex128)
        yc: NDArray[Any] = (x.real * (1 - m) + v.real * m) + 1j * (x.imag * (1 - m) + v.imag * m)
        return yc
    y: NDArray[Any] = np.asarray(x, dtype=np.float64) * (1 - m) + v * m
    return y


def chorus(
    samples: ArrayLike,
    delay: float,
    depth: float,
    rate: float,
    sample_rate: float,
    voices: int,
    mix: float,
) -> NDArray[np.complex128] | NDArray[np.float64]:
    """The mean of ``voices`` vibratos with LFO phases ``2 pi k / voices``, mixed with the dry
    signal (conventions: Chorus; ADR 0273)."""
    nv = count(voices, "voices")
    if nv < 1:
        raise ValueError("voices must be at least 1")
    m = real(mix, "mix")
    if not 0 <= m <= 1:
        raise ValueError("mix must be in [0, 1]")
    x, dl, dp, f, fs = _vibrato_args(samples, delay, depth, rate, sample_rate)
    total = _vibrato_read(x, dl, dp, f, fs, 0.0)
    for k in range(1, nv):
        total = total + _vibrato_read(x, dl, dp, f, fs, 2.0 * np.pi * k / nv)
    return _dry_wet(x, total / nv, m)


def flanger(
    samples: ArrayLike,
    delay: float,
    depth: float,
    rate: float,
    sample_rate: float,
    mix: float,
) -> NDArray[np.complex128] | NDArray[np.float64]:
    """The vibrato mixed with the dry signal, ``x (1 - mix) + v mix`` (conventions: Flanger;
    ADR 0272)."""
    m = real(mix, "mix")
    if not 0 <= m <= 1:
        raise ValueError("mix must be in [0, 1]")
    x, dl, dp, f, fs = _vibrato_args(samples, delay, depth, rate, sample_rate)
    return _dry_wet(x, _vibrato_read(x, dl, dp, f, fs, 0.0), m)


def _phaser_chain(v: list[float], c: list[float], stages: int) -> NDArray[np.float64]:
    for _ in range(stages):
        x1 = y1 = 0.0
        out = []
        for cn, xn in zip(c, v, strict=True):
            yn = cn * xn + x1 - cn * y1
            x1, y1 = xn, yn
            out.append(yn)
        v = out
    return np.array(v, dtype=np.float64)


def phaser(
    samples: ArrayLike,
    stages: int,
    low: float,
    high: float,
    rate: float,
    sample_rate: float,
    mix: float,
) -> NDArray[np.complex128] | NDArray[np.float64]:
    """``stages`` first-order allpasses whose break frequency sweeps from ``low`` to ``high``
    under a cosine LFO, mixed with the dry signal (conventions: Phaser; ADR 0274)."""
    ns = count(stages, "stages")
    if ns < 1:
        raise ValueError("stages must be at least 1")
    fs = real(sample_rate, "sample_rate")
    if not fs > 0:
        raise ValueError("sample_rate must be positive")
    lo = real(low, "low")
    hi = real(high, "high")
    if not 0 < lo <= hi < fs / 2:
        raise ValueError("need 0 < low <= high < sample_rate / 2")
    f = real(rate, "rate")
    m = real(mix, "mix")
    if not 0 <= m <= 1:
        raise ValueError("mix must be in [0, 1]")
    x = _vector(samples, "samples")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    _check_lfo_phase(f, fs, x.size)
    # Everything as a ratio to fs: n/fs overflows at a subnormal rate, 2 pi f and pi fc near
    # 2^1023, and a subnormal fc keeps too few bits.
    w = 2.0 * math.pi * (f / fs)
    nl, nh = lo / fs, hi / fs
    c = []
    for n in range(x.size):
        t = math.tan(math.pi * (nl + (nh - nl) * ((1 - math.cos(w * n)) / 2)))
        c.append((t - 1) / (t + 1))
    if np.iscomplexobj(x):
        wet: NDArray[Any] = _phaser_chain(x.real.tolist(), c, ns) + 1j * _phaser_chain(
            x.imag.tolist(), c, ns
        )
    else:
        wet = _phaser_chain(np.asarray(x, dtype=np.float64).tolist(), c, ns)
    return _dry_wet(x, wet, m)


def tremolo(
    samples: ArrayLike, rate: float, depth: float, sample_rate: float
) -> NDArray[np.complex128] | NDArray[np.float64]:
    """Multiply by the gain ``1 - depth (1 - cos(2 pi rate n / fs)) / 2`` (conventions: Tremolo;
    ADR 0261)."""
    f = real(rate, "rate")
    d = real(depth, "depth")
    if not 0 <= d <= 1:
        raise ValueError("depth must be in [0, 1]")
    fs = real(sample_rate, "sample_rate")
    if not fs > 0:
        raise ValueError("sample_rate must be positive")
    x = _vector(samples, "samples")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    _check_lfo_phase(f, fs, x.size)
    c = np.cos(2.0 * np.pi * (f / fs) * np.arange(x.size))
    y: NDArray[Any] = x * (1 - d * (1 - c) / 2)
    return y


def slicer(samples: ArrayLike, rate: float, duty: float, sample_rate: float) -> NDArray[np.float64]:
    """Trance gate: pass the first ``duty`` of each ``1/rate`` second cycle and mute the rest
    (conventions: Slicer; ADR 0294)."""
    f = real(rate, "rate")
    if not f >= 0:
        raise ValueError("rate must be at least 0")
    d = real(duty, "duty")
    if not 0 <= d <= 1:
        raise ValueError("duty must be in [0, 1]")
    fs = _rate(sample_rate)
    x = _mono(samples)
    # The exact remainder first (ADR 0669): n/fs and f/fs, or (f/fs)·n, can overflow
    t = (math.fmod(f, fs) / fs) * np.arange(x.size)
    y: NDArray[np.float64] = np.where(t - np.floor(t) < d, x, 0.0)
    return y


def tape_stop(samples: ArrayLike, start: int, length: int) -> NDArray[np.float64]:
    """Slow the playback from sample ``start`` to a halt over ``length`` samples, read with
    linear interpolation, then silence (conventions: Tape stop; ADR 0296)."""
    s = count(start, "start")
    n_len = count(length, "length")
    if n_len < 1:
        raise ValueError("length must be at least 1")
    x = _mono(samples)
    k = (np.arange(x.size) - s).astype(np.float64)
    y = x.copy()
    mid = (k >= 1) & (k < n_len)
    km = k[mid]
    p = s + (km - km * (km + 1) / (2.0 * n_len))
    i = np.floor(p).astype(np.int64)
    f = p - i
    y[mid] = x[i] * (1 - f) + x[i + 1] * f
    y[k >= n_len] = 0.0
    return y


def _read_linear(x: NDArray[np.float64], p: NDArray[np.float64]) -> NDArray[np.float64]:
    """``x`` at positions ``p`` with linear interpolation, ``x[k] = 0`` outside the signal."""
    i = np.floor(p).astype(np.int64)
    f = p - i
    pad = np.concatenate([[0.0], x, [0.0]])
    lo = pad[np.clip(i, -1, x.size) + 1]
    hi = pad[np.clip(i + 1, -1, x.size) + 1]
    y: NDArray[np.float64] = lo * (1 - f) + hi * f
    return y


def pitch_shift(samples: ArrayLike, ratio: float, window: float) -> NDArray[np.float64]:
    """Shift the pitch by ``ratio`` with two crossfaded taps whose delays ramp through a
    ``window``-sample line (conventions: Delay-line pitch shifter; ADR 0302)."""
    r = real(ratio, "ratio")
    if not r > 0:
        raise ValueError("ratio must be positive")
    w = real(window, "window")
    if not w >= 1:
        raise ValueError("window must be at least 1")
    x = _mono(samples)
    n = np.arange(x.size)
    t = (1 - r) * (n / w)
    phi = t - np.floor(t)
    phi_b = (phi + 0.5) - np.floor(phi + 0.5)
    a = _read_linear(x, n - w * phi)
    b = _read_linear(x, n - w * phi_b)
    y: NDArray[np.float64] = np.sin(np.pi * phi) ** 2 * a + np.cos(np.pi * phi) ** 2 * b
    return y


def ring_modulate(
    samples: ArrayLike, frequency: float, sample_rate: float, *, phase: float = 0.0
) -> NDArray[np.complex128] | NDArray[np.float64]:
    """Multiply by the carrier ``cos(2 pi f n / fs + phase)`` (conventions: Ring modulator;
    ADR 0260)."""
    f = real(frequency, "frequency")
    fs = real(sample_rate, "sample_rate")
    if not fs > 0:
        raise ValueError("sample_rate must be positive")
    ph = real(phase, "phase")
    x = _vector(samples, "samples")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    _check_lfo_phase(f, fs, x.size, ph)
    arg = 2.0 * np.pi * (f / fs) * np.arange(x.size) + ph
    y: NDArray[Any] = x * np.cos(arg)
    return y


@dataclass(frozen=True, eq=False)
class MidSide:
    """The mid and side channels of a stereo pair (conventions: Mid/side coding; ADR 0264)."""

    mid: NDArray[np.float64]
    side: NDArray[np.float64]


@dataclass(frozen=True, eq=False)
class LeftRight:
    """The left and right channels of a stereo pair (conventions: Mid/side coding; ADR 0264)."""

    left: NDArray[np.float64]
    right: NDArray[np.float64]


def _stereo(
    p: ArrayLike, q: ArrayLike, names: tuple[str, str]
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    out = []
    for v, name in zip((p, q), names, strict=True):
        x = _vector(v, name)
        if np.iscomplexobj(x):
            raise ValueError(f"{name} must be real")
        if not np.all(np.isfinite(x)):
            raise ValueError(f"{name} must be finite")
        out.append(np.asarray(x, dtype=np.float64))
    if out[0].size != out[1].size:
        raise ValueError(f"{names[0]} and {names[1]} must have the same length")
    return out[0], out[1]


def mid_side_encode(left: ArrayLike, right: ArrayLike) -> MidSide:
    """``mid = (left + right)/2``, ``side = (left - right)/2`` (conventions: Mid/side coding;
    ADR 0264)."""
    a, b = _stereo(left, right, ("left", "right"))
    with np.errstate(over="ignore"):  # past the doubles: halves first, below
        mid, side = (a + b) / 2, (a - b) / 2
    for v, h in ((mid, a / 2 + b / 2), (side, a / 2 - b / 2)):
        bad = ~np.isfinite(v)
        v[bad] = h[bad]  # exact halves, so a value that fits is not lost (ADR 0881)
    return MidSide(mid, side)


def mid_side_decode(mid: ArrayLike, side: ArrayLike) -> LeftRight:
    """``left = mid + side``, ``right = mid - side`` (conventions: Mid/side coding; ADR 0264)."""
    m, s = _stereo(mid, side, ("mid", "side"))
    return LeftRight(m + s, m - s)


def stereo_width(left: ArrayLike, right: ArrayLike, width: float) -> LeftRight:
    """Scale the side channel by ``width``: 0 is mono, 1 unchanged (conventions: Stereo width;
    ADR 0267)."""
    w = real(width, "width")
    if not w >= 0:
        raise ValueError("width must be at least 0")
    a, b = _stereo(left, right, ("left", "right"))
    with np.errstate(over="ignore", invalid="ignore"):  # inf, or 0 times inf: halves below
        m = (a + b) / 2
        s = ((a - b) / 2) * w
    bad = ~(np.isfinite(m) & np.isfinite(s))
    if bad.any():  # a sum past the doubles: exact halves first (ADR 0881)
        m[bad] = a[bad] / 2 + b[bad] / 2
        with np.errstate(over="ignore"):  # a wide image past the doubles is infinite
            s[bad] = (a[bad] / 2 - b[bad] / 2) * w
    with np.errstate(over="ignore"):
        return LeftRight(m + s, m - s)


def balance(left: ArrayLike, right: ArrayLike, position: float) -> LeftRight:
    """Turn down the side away from ``position`` (-1 left, 1 right) by ``1 - |position|``; the
    near side is unchanged (conventions: Stereo balance; ADR 0277)."""
    p = real(position, "position")
    if not -1 <= p <= 1:
        raise ValueError("position must be from -1 to 1")
    a, b = _stereo(left, right, ("left", "right"))
    gl = 1 - p if p > 0 else 1.0
    gr = 1 + p if p < 0 else 1.0
    return LeftRight(a * gl, b * gr)


def pan(samples: ArrayLike, position: float, *, law: str = "constant_power") -> LeftRight:
    """Pan a mono signal to left and right, ``position`` from -1 (left) to 1 (right)
    (conventions: Panner; ADR 0265)."""
    p = real(position, "position")
    if not -1 <= p <= 1:
        raise ValueError("position must be from -1 to 1")
    _check_law(law)
    gl, gr = _pan_gains(p, law)
    x = _mono(samples)
    return LeftRight(x * gl, x * gr)


def _check_law(law: str) -> None:
    if law not in ("constant_power", "linear"):
        raise ValueError('law must be "constant_power" or "linear"')


def _pan_gains(p: float, law: str) -> tuple[float, float]:
    if law == "constant_power":
        theta = (p + 1) * (math.pi / 4)
        return math.cos(theta), math.sin(theta)
    return (1 - p) / 2, (1 + p) / 2


def _mono(samples: ArrayLike) -> NDArray[np.float64]:
    x = _vector(samples, "samples")
    if np.iscomplexobj(x):
        raise ValueError("samples must be real")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    return np.asarray(x, dtype=np.float64)


def ping_pong_delay(samples: ArrayLike, delay: int, feedback: float, mix: float) -> LeftRight:
    """Echoes every ``delay`` samples that alternate left and right, each bounce scaled by
    ``feedback``, mixed with the dry signal (conventions: Ping-pong delay; ADR 0275)."""
    d = count(delay, "delay")
    if d < 1:
        raise ValueError("delay must be at least 1")
    g = real(feedback, "feedback")
    if not abs(g) < 1:
        raise ValueError("feedback must be in (-1, 1)")
    m = real(mix, "mix")
    if not 0 <= m <= 1:
        raise ValueError("mix must be in [0, 1]")
    x = _mono(samples)
    xs = x.tolist()
    a = [0.0] * len(xs)
    b = [0.0] * len(xs)
    for n in range(d, len(xs)):
        a[n] = xs[n - d] + g * b[n - d]
        b[n] = g * a[n - d]
    dry = x * (1 - m)
    return LeftRight(dry + np.array(a) * m, dry + np.array(b) * m)


def haas(samples: ArrayLike, delay: int, *, side: str = "right") -> LeftRight:
    """A mono signal on both sides, one side ``delay`` samples late (conventions: Haas
    widener; ADR 0276)."""
    d = count(delay, "delay")
    if d < 0:
        raise ValueError("delay must be at least 0")
    if side not in ("left", "right"):
        raise ValueError('side must be "left" or "right"')
    x = _mono(samples)
    late = np.zeros_like(x)
    if d < x.size:
        late[d:] = x[: x.size - d]
    return LeftRight(late, x.copy()) if side == "left" else LeftRight(x.copy(), late)


def auto_pan(
    samples: ArrayLike,
    rate: float,
    depth: float,
    sample_rate: float,
    *,
    law: str = "constant_power",
) -> LeftRight:
    """Pan under a cosine LFO, position ``depth cos(2 pi rate n / fs)`` (conventions:
    Auto-panner; ADR 0270)."""
    f = real(rate, "rate")
    d = real(depth, "depth")
    if not 0 <= d <= 1:
        raise ValueError("depth must be in [0, 1]")
    fs = real(sample_rate, "sample_rate")
    if not fs > 0:
        raise ValueError("sample_rate must be positive")
    _check_law(law)
    x = _mono(samples)
    _check_lfo_phase(f, fs, x.size)
    w = 2.0 * math.pi * (f / fs)
    gains = [_pan_gains(d * math.cos(w * n), law) for n in range(x.size)]
    g = np.array(gains, dtype=np.float64).reshape(x.size, 2)
    return LeftRight(x * g[:, 0], x * g[:, 1])


def saturate(samples: ArrayLike, drive: float) -> NDArray[np.float64]:
    """Tanh saturator ``tanh(drive x) / tanh(drive)``, unity at ``x = +-1`` (conventions: Tanh
    saturator; ADR 0259)."""
    d = real(drive, "drive")
    if not d > 0:
        raise ValueError("drive must be positive")
    x = _vector(samples, "samples")
    if np.iscomplexobj(x):
        raise ValueError("samples must be real")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    y: NDArray[np.float64] = np.tanh(d * np.asarray(x, dtype=np.float64)) / np.tanh(d)
    return y


def expand(
    samples: ArrayLike,
    threshold_db: float,
    ratio: float,
    attack: float,
    release: float,
    *,
    knee_db: float = 0.0,
    makeup_db: float = 0.0,
) -> NDArray[np.complex128] | NDArray[np.float64]:
    """Downward expander: envelope follower, expander gain in dB, makeup, applied per sample
    (conventions: Downward expander; ADR 0258)."""
    t = real(threshold_db, "threshold_db")
    r = real(ratio, "ratio")
    if not r >= 1:
        raise ValueError("ratio must be at least 1")
    w = real(knee_db, "knee_db")
    if not w >= 0:
        raise ValueError("knee_db must be at least 0")
    mk = real(makeup_db, "makeup_db")
    x = _vector(samples, "samples")
    e = envelope_follower(x, attack, release)
    g = np.zeros(x.size)
    pos = e > 0
    if np.any(pos):
        g[pos] = expander_gain(20 * np.log10(e[pos]), t, r, knee_db=w)
    y: NDArray[Any] = x * np.power(10.0, (g + mk) / 20)
    return y


def compress(
    samples: ArrayLike,
    threshold_db: float,
    ratio: float,
    attack: float,
    release: float,
    *,
    knee_db: float = 0.0,
    makeup_db: float = 0.0,
) -> NDArray[np.complex128] | NDArray[np.float64]:
    """Feed-forward compressor: envelope follower, compressor gain in dB, makeup, applied per
    sample (conventions: Feed-forward compressor; ADR 0257)."""
    t = real(threshold_db, "threshold_db")
    r = real(ratio, "ratio")
    if not r >= 1:
        raise ValueError("ratio must be at least 1")
    w = real(knee_db, "knee_db")
    if not w >= 0:
        raise ValueError("knee_db must be at least 0")
    mk = real(makeup_db, "makeup_db")
    x = _vector(samples, "samples")
    y: NDArray[Any] = x * _compress_factors(x, attack, release, t, r, w, mk)
    return y


def _compress_factors(
    key: NDArray[Any], attack: float, release: float, t: float, r: float, w: float, mk: float
) -> NDArray[np.float64]:
    e = envelope_follower(key, attack, release)
    g = np.zeros(key.size)
    pos = e > 0
    if np.any(pos):
        g[pos] = compressor_gain(20 * np.log10(e[pos]), t, r, knee_db=w)
    f: NDArray[np.float64] = np.power(10.0, (g + mk) / 20)
    return f


def duck(
    samples: ArrayLike,
    key: ArrayLike,
    threshold_db: float,
    ratio: float,
    attack: float,
    release: float,
    *,
    knee_db: float = 0.0,
    makeup_db: float = 0.0,
) -> NDArray[np.complex128] | NDArray[np.float64]:
    """Sidechain compressor: the compressor's gain from the envelope of ``key``, applied to
    ``samples`` (conventions: Sidechain compressor; ADR 0278)."""
    t = real(threshold_db, "threshold_db")
    r = real(ratio, "ratio")
    if not r >= 1:
        raise ValueError("ratio must be at least 1")
    w = real(knee_db, "knee_db")
    if not w >= 0:
        raise ValueError("knee_db must be at least 0")
    mk = real(makeup_db, "makeup_db")
    k = _vector(key, "key")
    if np.iscomplexobj(k):
        raise ValueError("key must be real")
    x = _vector(samples, "samples")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    if x.size != k.size:
        raise ValueError("samples and key must have the same length")
    y: NDArray[Any] = x * _compress_factors(k, attack, release, t, r, w, mk)
    return y


def expander_gain(
    level_db: ArrayLike, threshold_db: float, ratio: float, *, knee_db: float = 0.0
) -> NDArray[np.float64]:
    """Static downward-expander gain in dB: 0 above the threshold, slope ``ratio - 1`` below, with
    a quadratic knee of width ``knee_db`` (conventions: Downward-expander gain computer;
    ADR 0256)."""
    t = real(threshold_db, "threshold_db")
    r = real(ratio, "ratio")
    if not r >= 1:
        raise ValueError("ratio must be at least 1")
    w = real(knee_db, "knee_db")
    if not w >= 0:
        raise ValueError("knee_db must be at least 0")
    x = _vector(level_db, "level_db")
    if np.iscomplexobj(x):
        raise ValueError("level_db must be real")
    if not np.all(np.isfinite(x)):
        raise ValueError("level_db must be finite")
    s = r - 1
    g = np.zeros(x.size)
    for n in range(x.size):
        d = float(x[n]) - t
        if 2 * d > w:
            g[n] = 0.0
        elif 2 * d < -w:
            g[n] = s * d
        elif w > 0:
            q = d - w / 2
            g[n] = -(s * q * q / (2 * w))
    return g


def limit(
    samples: ArrayLike, threshold: float, lookahead: int, release: float
) -> NDArray[np.complex128] | NDArray[np.float64]:
    """Lookahead peak limiter: the gain falls in time for the loudest sample ``lookahead`` ahead
    and recovers with a one-pole ``release`` (conventions: Lookahead peak limiter; ADR 0269)."""
    t = real(threshold, "threshold")
    if not t > 0:
        raise ValueError("threshold must be positive")
    la = count(lookahead, "lookahead")
    r_c = real(release, "release")
    if not 0 <= r_c < 1:
        raise ValueError("release must be in [0, 1)")
    x = _vector(samples, "samples")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    mag = np.abs(x)
    c = np.ones(x.size)
    loud = mag > t
    c[loud] = t / mag[loud]
    a = c.copy()
    for k in range(1, min(la, x.size - 1) + 1):
        a[:-k] = np.minimum(a[:-k], c[k:])
    g = np.empty(x.size)
    prev = 1.0
    for n in range(x.size):
        v = float(a[n])
        prev = v if v < prev else v + r_c * (prev - v)
        g[n] = prev
    if np.iscomplexobj(x):
        y: NDArray[Any] = x.real * g + 1j * (x.imag * g)
        return y
    return np.asarray(x, dtype=np.float64) * g


def noise_gate(
    samples: ArrayLike, threshold: float, *, hold: int = 0
) -> NDArray[np.complex128] | NDArray[np.float64]:
    """Pass samples while ``|x| > threshold`` and for ``hold`` samples after, 0 otherwise
    (conventions: Noise gate; ADR 0255)."""
    th = real(threshold, "threshold")
    if not th >= 0:
        raise ValueError("threshold must be at least 0")
    h = count(hold, "hold")
    x = _vector(samples, "samples")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    m = np.abs(x)
    keep = np.zeros(x.size, dtype=bool)
    c = h + 1
    for n in range(x.size):
        c = 0 if m[n] > th else min(c + 1, h + 1)
        keep[n] = c <= h
    y: NDArray[Any] = np.where(keep, x, 0)
    return y


def compressor_gain(
    level_db: ArrayLike, threshold_db: float, ratio: float, *, knee_db: float = 0.0
) -> NDArray[np.float64]:
    """Static compressor gain in dB: 0 below the threshold, slope ``1/ratio - 1`` above, with a
    quadratic knee of width ``knee_db`` (conventions: Compressor gain computer; ADR 0254)."""
    t = real(threshold_db, "threshold_db")
    r = real(ratio, "ratio")
    if not r >= 1:
        raise ValueError("ratio must be at least 1")
    w = real(knee_db, "knee_db")
    if not w >= 0:
        raise ValueError("knee_db must be at least 0")
    x = _vector(level_db, "level_db")
    if np.iscomplexobj(x):
        raise ValueError("level_db must be real")
    if not np.all(np.isfinite(x)):
        raise ValueError("level_db must be finite")
    s = 1 / r - 1
    g = np.zeros(x.size)
    for n in range(x.size):
        d = float(x[n]) - t
        if 2 * d < -w:
            g[n] = 0.0
        elif 2 * d > w:
            g[n] = s * d
        elif w > 0:
            q = d + w / 2
            g[n] = s * q * q / (2 * w)
    return g


def rectify(samples: ArrayLike, *, full: bool = True) -> NDArray[np.float64]:
    """Full-wave ``|x|`` or half-wave ``max(x, 0)`` rectifier (conventions: Rectifier;
    ADR 0253)."""
    full = flag(full, "full")
    x = _vector(samples, "samples")
    if np.iscomplexobj(x):
        raise ValueError("samples must be real")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    r = np.asarray(x, dtype=np.float64)
    y: NDArray[np.float64] = np.abs(r) if full else np.where(r > 0, r, 0.0)
    return y


def chebyshev_shaper(samples: ArrayLike, weights: ArrayLike) -> NDArray[np.float64]:
    """Waveshape by ``sum_k weights[k] T_k(x)``, Clenshaw's recurrence; a full-scale cosine in
    gives harmonic ``k`` at ``weights[k]`` (conventions: Chebyshev waveshaper; ADR 0321)."""
    x = _vector(samples, "samples")
    w = _vector(weights, "weights")
    if np.iscomplexobj(x) or np.iscomplexobj(w):
        raise ValueError("samples and weights must be real")
    if not (np.all(np.isfinite(x)) and np.all(np.isfinite(w))):
        raise ValueError("samples and weights must be finite")
    if not np.all(np.abs(x) <= 1):
        raise ValueError("samples must be within [-1, 1]")
    b1 = np.zeros(x.size)
    b2 = np.zeros(x.size)
    for k in range(w.size - 1, 0, -1):
        b1, b2 = w[k] + (2 * x * b1 - b2), b1
    y: NDArray[np.float64] = w[0] + (x * b1 - b2)
    return y


def sine_fold(samples: ArrayLike, drive: float) -> NDArray[np.float64]:
    """Fold samples smoothly through a sine, ``sin((pi/2) drive x)`` (conventions: Sine
    wavefolder; ADR 0323)."""
    g = real(drive, "drive")
    if not g > 0:
        raise ValueError("drive must be positive")
    x = _vector(samples, "samples")
    if np.iscomplexobj(x):
        raise ValueError("samples must be real")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    k = (math.pi / 2) * g
    y: NDArray[np.float64] = np.sin(k * x)
    return y


def wavefold(samples: ArrayLike, limit: float) -> NDArray[np.float64]:
    """Fold samples back into ``[-limit, limit]`` by reflecting about each limit, the triangle
    wave of period ``4 limit`` (conventions: Wavefolder; ADR 0252)."""
    lim = real(limit, "limit")
    if not lim > 0:
        raise ValueError("limit must be positive")
    x = _vector(samples, "samples")
    if np.iscomplexobj(x):
        raise ValueError("samples must be real")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    period = 4 * lim
    u = np.asarray(x, dtype=np.float64) + lim
    t = u - period * np.floor(u / period)
    y: NDArray[np.float64] = lim - np.abs(t - 2 * lim)
    return y


def hard_clip(samples: ArrayLike, limit: float) -> NDArray[np.complex128] | NDArray[np.float64]:
    """Clamp real samples to ``[-limit, limit]``; scale complex samples above ``limit`` in
    magnitude back to it, keeping the phase (conventions: Hard clipper; ADR 0251)."""
    lim = real(limit, "limit")
    if not lim >= 0:
        raise ValueError("limit must be at least 0")
    x = _vector(samples, "samples")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    y: NDArray[Any]
    if np.iscomplexobj(x):
        m = np.abs(x)
        over = m > lim
        y = x.copy()
        y[over] = x[over] * (lim / m[over])
        return y
    y = np.clip(np.asarray(x, dtype=np.float64), -lim, lim)
    return y


def soft_clip(samples: ArrayLike) -> NDArray[np.float64]:
    """Cubic soft clipper ``x - x^3/3`` on [-1, 1], held at ``+-2/3`` beyond
    (conventions: Cubic soft clipper; ADR 0250)."""
    x = _vector(samples, "samples")
    if np.iscomplexobj(x):
        raise ValueError("samples must be real")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    r = np.asarray(x, dtype=np.float64)
    y: NDArray[np.float64] = np.where(np.abs(r) < 1, r - r * r * r / 3, np.sign(r) * (2.0 / 3.0))
    return y


def _a_law_args(samples: ArrayLike, a: float) -> tuple[NDArray[np.float64], float]:
    av = real(a, "a")
    if not av >= 1:
        raise ValueError("a must be at least 1")
    x = _vector(samples, "samples")
    if np.iscomplexobj(x):
        raise ValueError("samples must be real")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    if np.any(np.abs(x) > 1):
        raise ValueError("samples must be within [-1, 1]")
    return np.asarray(x, dtype=np.float64), av


def a_law_compress(samples: ArrayLike, a: float = 87.6) -> NDArray[np.float64]:
    """Continuous A-law compression on [-1, 1]: ``A|x| / L`` below ``1/A``, else
    ``(1 + ln(A|x|)) / L`` with ``L = 1 + ln A`` (conventions: A-law companding; ADR 0249)."""
    x, av = _a_law_args(samples, a)
    big = 1 + math.log(av)
    m = np.abs(x)
    lin = m < 1 / av
    mag = np.empty(m.size)
    mag[lin] = av * m[lin] / big
    mag[~lin] = (1 + np.log(av * m[~lin])) / big
    y: NDArray[np.float64] = np.sign(x) * mag
    return y


def a_law_expand(samples: ArrayLike, a: float = 87.6) -> NDArray[np.float64]:
    """Continuous A-law expansion on [-1, 1], the inverse of :func:`a_law_compress`
    (conventions: A-law companding; ADR 0249)."""
    y, av = _a_law_args(samples, a)
    big = 1 + math.log(av)
    m = np.abs(y)
    lin = m < 1 / big
    mag = np.empty(m.size)
    mag[lin] = m[lin] * big / av
    mag[~lin] = np.exp(m[~lin] * big - 1) / av
    x: NDArray[np.float64] = np.sign(y) * mag
    return x


def _mu_law_args(samples: ArrayLike, mu: float) -> tuple[NDArray[np.float64], float]:
    m = real(mu, "mu")
    if not m > 0:
        raise ValueError("mu must be positive")
    x = _vector(samples, "samples")
    if np.iscomplexobj(x):
        raise ValueError("samples must be real")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    if np.any(np.abs(x) > 1):
        raise ValueError("samples must be within [-1, 1]")
    return np.asarray(x, dtype=np.float64), m


def mu_law_compress(samples: ArrayLike, mu: float = 255.0) -> NDArray[np.float64]:
    """Continuous mu-law compression ``sign(x) ln(1 + mu |x|) / ln(1 + mu)`` on [-1, 1]
    (conventions: mu-law companding; ADR 0248)."""
    x, m = _mu_law_args(samples, mu)
    y: NDArray[np.float64] = np.sign(x) * (np.log1p(m * np.abs(x)) / math.log1p(m))
    return y


def mu_law_expand(samples: ArrayLike, mu: float = 255.0) -> NDArray[np.float64]:
    """Continuous mu-law expansion ``sign(y) ((1 + mu)^|y| - 1) / mu`` on [-1, 1], the inverse of
    :func:`mu_law_compress` (conventions: mu-law companding; ADR 0248)."""
    y, m = _mu_law_args(samples, mu)
    x: NDArray[np.float64] = np.sign(y) * (np.expm1(np.abs(y) * math.log1p(m)) / m)
    return x


def quantize(
    samples: ArrayLike, step: float, *, levels: int | None = None
) -> NDArray[np.complex128] | NDArray[np.float64]:
    """Mid-tread uniform quantizer ``step round(x / step)``, ties to even, optionally saturating at
    ``levels`` levels; complex parts separately (conventions: Uniform quantizer; ADR 0247)."""
    q = real(step, "step")
    if not q > 0:
        raise ValueError("step must be positive")
    top: int | None = None
    if levels is not None:
        n_l = count(levels, "levels")
        if n_l < 1 or n_l % 2 == 0:
            raise ValueError("levels must be an odd integer of at least 1")
        top = (n_l - 1) // 2
    x = _vector(samples, "samples")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")

    def part(v: NDArray[np.float64]) -> NDArray[np.float64]:
        k = np.rint(v / q)
        if top is not None:
            k = np.clip(k, -top, top)
        return q * k

    if np.iscomplexobj(x):
        return part(x.real) + 1j * part(x.imag)
    return part(np.asarray(x, dtype=np.float64))


def normalize_peak(
    samples: ArrayLike, peak: float = 1.0
) -> NDArray[np.complex128] | NDArray[np.float64]:
    """Scale by ``peak / max |x|`` so the largest magnitude is ``peak`` (conventions: Peak
    normalization; ADR 0268)."""
    p = real(peak, "peak")
    if not p > 0:
        raise ValueError("peak must be positive")
    x = _vector(samples, "samples")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    top = float(np.max(np.abs(x)))
    if top == 0:
        raise ValueError("samples must not all be zero")
    g = p / top
    if np.iscomplexobj(x):
        y: NDArray[Any] = x.real * g + 1j * (x.imag * g)
        return y
    return np.asarray(x, dtype=np.float64) * g


def bitcrush(samples: ArrayLike, bits: int, *, hold: int = 1) -> NDArray[np.float64]:
    """Hold every ``hold``-th sample, then round to ``bits`` bits of full scale +-1
    (conventions: Bitcrusher; ADR 0266)."""
    b = count(bits, "bits")
    if not 2 <= b <= 24:
        raise ValueError("bits must be from 2 to 24")
    h = count(hold, "hold")
    if h < 1:
        raise ValueError("hold must be at least 1")
    x = _vector(samples, "samples")
    if np.iscomplexobj(x):
        raise ValueError("samples must be real")
    held = np.real(sample_and_hold(x, h))
    return np.real(quantize(held, 2.0 ** (1 - b), levels=2**b - 1))


def dead_zone(samples: ArrayLike, width: float) -> NDArray[np.float64]:
    """Soft threshold: 0 where ``|x| <= width``, otherwise ``x`` moved ``width`` toward 0
    (conventions: Dead zone; ADR 0246)."""
    w = real(width, "width")
    if not w >= 0:
        raise ValueError("width must be at least 0")
    x = _vector(samples, "samples")
    if np.iscomplexobj(x):
        raise ValueError("samples must be real")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    y = np.zeros(x.size)
    up = x > w
    down = x < -w
    y[up] = x[up] - w
    y[down] = x[down] + w
    return y


def schmitt_trigger(samples: ArrayLike, low: float, high: float) -> NDArray[np.uint8]:
    """Comparator with hysteresis: 1 after a sample above ``high``, 0 after one below ``low``,
    otherwise held, from 0 (conventions: Schmitt trigger; ADR 0244)."""
    lo = real(low, "low")
    hi = real(high, "high")
    if not lo < hi:
        raise ValueError("low must be below high")
    x = _vector(samples, "samples")
    if np.iscomplexobj(x):
        raise ValueError("samples must be real")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    y = np.empty(x.size, dtype=np.uint8)
    state = 0
    for n in range(x.size):
        v = float(x[n])
        if v > hi:
            state = 1
        elif v < lo:
            state = 0
        y[n] = state
    return y


def slew_limiter(samples: ArrayLike, rise: float, fall: float) -> NDArray[np.float64]:
    """Limit each step to at most ``rise`` up and ``fall`` down, from rest (conventions:
    Slew-rate limiter; ADR 0242)."""
    up = real(rise, "rise")
    if not up > 0:
        raise ValueError("rise must be positive")
    down = real(fall, "fall")
    if not down > 0:
        raise ValueError("fall must be positive")
    x = _vector(samples, "samples")
    if np.iscomplexobj(x):
        raise ValueError("samples must be real")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    y = np.empty(x.size)
    prev = 0.0
    for n in range(x.size):
        v = float(x[n])
        d = v - prev
        if d > up:
            prev = prev + up
        elif d < -down:
            prev = prev - down
        else:
            prev = v
        y[n] = prev
    return y


def moving_average(samples: ArrayLike, length: int) -> NDArray[np.complex128] | NDArray[np.float64]:
    """Mean of the ``length`` samples ending at each sample, zeros before the start (conventions:
    Moving average; ADR 0241)."""
    m = count(length, "length")
    if m < 1:
        raise ValueError("length must be at least 1")
    x = _vector(samples, "samples")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    # -0 before the start leaves each window's sum as it was, signed zeros too: -0 + v is v
    a = np.concatenate((np.full(m - 1, -0.0, dtype=x.dtype), x))
    y: NDArray[Any] = np.empty_like(x)
    rows = max(1, (1 << 20) // m)
    for b in range(0, x.size, rows):
        w = np.lib.stride_tricks.sliding_window_view(a, m)[b : b + rows]
        with np.errstate(over="ignore", invalid="ignore"):  # inf, NaN: rescaled below
            y[b : b + rows] = np.cumsum(w, axis=1)[:, -1] / m  # in order along each window
    bad = np.flatnonzero(~np.isfinite(y))
    if bad.size:  # a window's sum overflowed: sum it again times 2^-c, 2^c >= m (ADR 0878)
        c = (m - 1).bit_length()
        for n in bad:
            y[n] = np.cumsum(a[n : n + m] * 2.0**-c)[-1] / m * 2.0**c
    return y


def moving_rms(samples: ArrayLike, length: int) -> NDArray[np.float64]:
    """RMS of the ``length`` samples ending at each sample, zeros before the start (conventions:
    Moving RMS; ADR 0239)."""
    m = count(length, "length")
    if m < 1:
        raise ValueError("length must be at least 1")
    x = _vector(samples, "samples")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    # zeros before the start leave each window's sum as it was: 0 + 0 is 0
    a = np.concatenate((np.zeros(m - 1), np.abs(x).astype(np.float64)))
    y = np.empty(x.size)
    rows = max(1, (1 << 20) // m)
    for b in range(0, x.size, rows):
        w = np.lib.stride_tricks.sliding_window_view(a, m)[b : b + rows]
        # each window at the power of 2 of its largest magnitude, exactly (ADR 0634)
        top = np.max(w, axis=1)
        e = np.where(top > 0, np.frexp(top)[1] - 1, 0)
        sc = np.ldexp(w, -e[:, None])
        acc = np.cumsum(sc * sc, axis=1)[:, -1]  # in order along each window
        y[b : b + rows] = np.ldexp(np.sqrt(acc / m), e)
    return y


def decimate(
    x: ArrayLike, factor: int, taps: ArrayLike | None = None
) -> NDArray[np.complex128] | NDArray[np.float64]:
    """``resample(x, 1, factor, taps)``."""
    return resample(x, 1, factor, taps)


def gammatone(
    center_frequency: float,
    sample_rate: float,
    length: int,
    *,
    order: int = 4,
    bandwidth_factor: float = 1.019,
) -> NDArray[np.float64]:
    """Sampled gammatone impulse response ``t^(N-1) exp(-2 pi b ERB t) cos(2 pi f_c t)``, scaled
    to unit gain at ``f_c`` (conventions: FIR filters, Gammatone; ADR 0161)."""
    fs = real(sample_rate, "sample_rate")
    if not (math.isfinite(fs) and fs > 0):
        raise ValueError("sample_rate must be finite and positive")
    fc = real(center_frequency, "center_frequency")
    if not (math.isfinite(fc) and 0 < fc < fs / 2):
        raise ValueError("need 0 < center_frequency < sample_rate/2")
    n = count(length, "length")
    if n < 1:
        raise ValueError("length must be at least 1")
    k = count(order, "order")
    if k < 1:
        raise ValueError("order must be at least 1")
    b = real(bandwidth_factor, "bandwidth_factor")
    if not (math.isfinite(b) and b > 0):
        raise ValueError("bandwidth_factor must be finite and positive")
    # in sample time, t = n/fs: the factor fs^(1-N) cancels in the gain, and the envelope
    # n^(N-1) exp(-a n) is taken relative to its largest tap, m, in logs (ADR 0846)
    a = 2 * math.pi * b * (float(units.erb_bandwidth(fc)) / fs)
    w = 2 * math.pi * (fc / fs)
    idx = np.arange(n)
    first = 0 if k == 1 else 1
    peak = n - 1.0 if k - 1 >= a * (n - 1) else (k - 1) / a
    m = max(first, math.floor(peak))
    if m + 1 < n and k > 1 and (k - 1) * math.log((m + 1) / m) > a:
        m += 1
    env = np.zeros(n)
    if m < n:
        env[m] = 1.0
    j = np.flatnonzero((idx >= first) & (idx != m))
    power = (k - 1) * np.log(j / m) if k > 1 else 0.0
    with np.errstate(over="ignore"):  # a decay past the doubles is exp(-inf) = 0
        env[j] = np.exp(power - a * (j - m))
    g = env * np.cos(w * idx)
    gain = math.hypot(float(np.sum(g * np.cos(w * idx))), float(np.sum(g * np.sin(w * idx))))
    if not gain > 0:
        raise ValueError("the response is zero at center_frequency; use a longer length")
    return np.asarray(g / gain, dtype=np.float64)


def _weighting_sos(
    sample_rate: float, sections: list[list[tuple[bool, float]]]
) -> NDArray[np.float64]:
    """Sections of first-order factors ``(high_pass, pole_hz)`` by the bilinear transform, the
    first scaled for unit gain at 1 kHz (conventions: Weighting filters; ADR 0165)."""
    fs = real(sample_rate, "sample_rate")
    if not (math.isfinite(fs) and fs > 2000):
        raise ValueError("sample_rate must be finite and above 2000 Hz")
    k = 2 * fs
    big_omega = k * math.tan(math.pi * 1000 / fs)
    rows: list[list[float]] = []
    magnitude = 1.0
    for pair in sections:
        factors = []
        for high, hz in pair:
            w = 2 * math.pi * hz
            d = k + w
            factors.append((k / d, -k / d, (w - k) / d) if high else (w / d, w / d, (w - k) / d))
            magnitude *= (big_omega if high else w) / math.hypot(big_omega, w)
        (p0, p1, pa), (q0, q1, qa) = factors
        rows.append([p0 * q0, p0 * q1 + p1 * q0, p1 * q1, 1.0, pa + qa, pa * qa])
    rows[0][:3] = [v / magnitude for v in rows[0][:3]]
    return _usable(rows)


def a_weighting_sos(sample_rate: float) -> NDArray[np.float64]:
    """The IEC 61672-1 A-weighting filter by the bilinear transform, three second-order sections,
    0 dB at 1 kHz (conventions: Weighting filters; ADR 0165)."""
    f1, f2, f3, f4 = units.WEIGHTING_POLES
    return _weighting_sos(
        sample_rate,
        [[(True, f1), (True, f1)], [(True, f2), (True, f3)], [(False, f4), (False, f4)]],
    )


def c_weighting_sos(sample_rate: float) -> NDArray[np.float64]:
    """The IEC 61672-1 C-weighting filter by the bilinear transform, two second-order sections,
    0 dB at 1 kHz (conventions: Weighting filters; ADR 0165)."""
    f1, _, _, f4 = units.WEIGHTING_POLES
    return _weighting_sos(sample_rate, [[(True, f1), (True, f1)], [(False, f4), (False, f4)]])
