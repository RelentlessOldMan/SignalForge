"""FFT, frequency axes, windows, Welch PSD, Lomb-Scargle, occupied bandwidth and channel power.

Definitions are in docs/conventions.md (Spectra) and docs/adr/0006-fft-windows-spectra.md.
"""

from __future__ import annotations

import math
import sys
from dataclasses import dataclass
from typing import Any

import numpy as np
from numpy.typing import ArrayLike, NDArray

from . import _checks, units
from ._checks import count, flag, real, real_values, reals, sample_values

_COSINE_SUMS: dict[str, tuple[float, ...]] = {
    "rectangular": (1.0,),
    "hann": (0.5, 0.5),
    "hamming": (0.54, 0.46),
    "blackman": (0.42, 0.5, 0.08),
    "blackman_harris": (0.35875, 0.48829, 0.14128, 0.01168),
    "flattop": (0.21557895, 0.41663158, 0.277263158, 0.083578947, 0.006947368),
}

WINDOWS = (*_COSINE_SUMS, "kaiser")

KAISER_MAX_BETA = 700.0
"""Largest Kaiser beta: I0(beta) overflows a double just above 713."""


def _vector(x: ArrayLike, what: str) -> NDArray[np.complex128] | NDArray[np.float64]:
    a = np.asarray(x)
    if a.ndim != 1:
        raise ValueError(f"{what} must be one-dimensional")
    a = sample_values(a, what)  # bools, strings and times are not numbers (ADR 0709)
    if np.iscomplexobj(a):
        return np.asarray(a, dtype=np.complex128)
    return np.asarray(a, dtype=np.float64)


def _dft(x: NDArray[Any], inverse: bool = False) -> NDArray[np.complex128]:
    """``np.fft`` along the last axis, each row first brought by a power of 2 to a largest part
    in [1, 2) and put back after, the inverse's ``1/N`` taken in between: no sum overflows or
    underflows where the result does not (ADR 1010). Rows with a non-finite part are left as
    they are."""
    z = np.asarray(x, dtype=np.complex128)
    top = np.maximum(np.abs(z.real), np.abs(z.imag)).max(axis=-1, keepdims=True)
    ok = np.isfinite(top) & (top > 0)
    e = np.where(ok, np.frexp(np.where(ok, top, 1.0))[1] - 1, 0)
    s = np.empty_like(z)
    s.real, s.imag = np.ldexp(z.real, -e), np.ldexp(z.imag, -e)
    y = np.fft.ifft(s) if inverse else np.fft.fft(s)
    out = np.empty_like(y)
    with np.errstate(over="ignore"):  # past the doubles only where the result is
        out.real, out.imag = np.ldexp(y.real, e), np.ldexp(y.imag, e)
    return out


def fft(samples: ArrayLike) -> NDArray[np.complex128]:
    """Forward DFT, unnormalized: ``X[k] = sum x[n] exp(-2j*pi*k*n/N)``. Needs ``N >= 1``."""
    x = _vector(samples, "samples")
    if x.size == 0:
        raise ValueError("fft needs at least one sample")
    return _dft(x)


def ifft(spectrum: ArrayLike) -> NDArray[np.complex128]:
    """Inverse DFT, scaled by ``1/N``. Needs ``N >= 1``."""
    x = _vector(spectrum, "spectrum")
    if x.size == 0:
        raise ValueError("ifft needs at least one bin")
    return _dft(x, inverse=True)


def fft_frequencies(n: int, sample_rate: float, shifted: bool = False) -> NDArray[np.float64]:
    """Bin frequencies of an ``n``-point FFT: NumPy ``fftfreq`` order, or ``fftshift`` order."""
    shifted = flag(shifted, "shifted")
    if count(n, "n") < 1:
        raise ValueError("n must be at least 1")
    sample_rate = _checks.positive(sample_rate, "sample_rate")
    i = np.arange(n)
    k = i - n // 2 if shifted else np.where(i <= (n - 1) // 2, i, i - n)
    return np.asarray(k * (sample_rate / n), dtype=np.float64)


def window(
    name: str, n: int, *, symmetric: bool = False, beta: float | None = None
) -> NDArray[np.float64]:
    """A named window of length ``n``; periodic unless ``symmetric``. ``kaiser`` needs ``beta``."""
    symmetric = flag(symmetric, "symmetric")
    n = count(n, "n")
    if name == "kaiser":
        if beta is None or not 0 <= beta <= KAISER_MAX_BETA:
            raise ValueError(f"kaiser needs 0 <= beta <= {KAISER_MAX_BETA:g}")
    elif name not in _COSINE_SUMS:
        raise ValueError(f"unknown window {name!r}; known: {', '.join(WINDOWS)}")
    elif beta is not None:
        raise ValueError("beta applies to the kaiser window only")
    if n == 0:
        return np.zeros(0)
    if n == 1:
        return np.ones(1)
    d = n - 1 if symmetric else n
    i = np.arange(n, dtype=np.float64)
    if name == "kaiser":
        assert beta is not None
        r = 2.0 * i / d - 1.0
        return np.asarray(np.i0(beta * np.sqrt(np.clip(1.0 - r * r, 0.0, None))) / np.i0(beta))
    w = np.zeros(n)
    for k, a in enumerate(_COSINE_SUMS[name]):
        w += (-1) ** k * a * np.cos(2.0 * np.pi * k * i / d)
    return w


_window_by_name = window


@dataclass(frozen=True)
class WindowStats:
    """Coherent gain ``sum(w)/N`` and equivalent noise bandwidth in bins ``N*sum(w^2)/sum(w)^2``."""

    coherent_gain: float
    enbw_bins: float


def window_stats(w: ArrayLike) -> WindowStats:
    """Coherent gain and ENBW (in bins) of a window. The window must not sum to zero."""
    a = reals(w, "window")
    if a.ndim != 1 or a.size == 0:
        raise ValueError("window must be a non-empty 1-D array")
    # Divided by 2^e, the exponent of its largest value, exactly, so no square leaves the
    # doubles; ENBW does not depend on the scale, the coherent gain is times 2^e (ADR 0657).
    e = _largest_exponent(a)
    a = np.ldexp(a, -e)
    s = float(np.sum(a))
    if s == 0:
        raise ValueError("window sums to zero")
    n = a.size
    with np.errstate(over="ignore"):
        gain = float(np.ldexp(s / n, e))
    return WindowStats(coherent_gain=gain, enbw_bins=n * float(np.sum(a * a)) / (s * s))


@dataclass(frozen=True)
class SpectralDensity:
    """A power spectral density in sample-units²/Hz; see docs/conventions.md (Spectra)."""

    frequencies: NDArray[np.float64]
    psd: NDArray[np.float64]
    sample_rate: float
    nperseg: int
    num_segments: int
    one_sided: bool
    bin_width: float
    enbw_hz: float
    nfft: int

    @property
    def span(self) -> Span | None:
        """``(0, fs/2)`` for a one-sided PSD (its DC and Nyquist bins are half bins), else None."""
        return (0.0, self.sample_rate / 2) if self.one_sided else None


@dataclass(frozen=True)
class Spectrogram:
    """Welch segments kept one per row, in sample-units²/Hz; see docs/conventions.md (Spectra)."""

    frequencies: NDArray[np.float64]
    times: NDArray[np.float64]
    psd: NDArray[np.float64]
    sample_rate: float
    nperseg: int
    num_segments: int
    one_sided: bool
    bin_width: float
    enbw_hz: float
    nfft: int

    @property
    def span(self) -> Span | None:
        """``(0, fs/2)`` for one-sided rows (their DC and Nyquist bins are half bins), else None."""
        return (0.0, self.sample_rate / 2) if self.one_sided else None


@dataclass(frozen=True)
class Stft:
    """Welch segments' DFTs kept complex, one row per segment, every bin in FFT order;
    see docs/conventions.md (Short-time Fourier transform, ADR 0684)."""

    frequencies: NDArray[np.float64]
    times: NDArray[np.float64]
    values: NDArray[np.complex128]
    sample_rate: float
    nperseg: int
    noverlap: int
    nfft: int
    num_segments: int


@dataclass(frozen=True)
class _Segments:
    x: NDArray[Any]
    n: int
    step: int
    count: int
    w: NDArray[np.float64]
    scale: float
    one_sided: bool
    detrend: str
    nfft: int
    scale_exp: int = 0  # the scale is ``scale * 2^scale_exp`` (ADR 0899)

    def power(self, s: int) -> NDArray[np.float64]:
        """``|FFT(w*detrended segment s)|^2``, unscaled, in FFT order."""
        return np.abs(self.spectrum(s)) ** 2

    def spectrum(self, s: int) -> NDArray[np.complex128]:
        """``FFT(w*detrended segment s)`` at length ``nfft``, in FFT order."""
        seg = self.x[s * self.step : s * self.step + self.n]
        if self.detrend != "none":
            seg = seg - np.mean(seg)
            if self.detrend == "linear" and self.n > 1:
                t = np.arange(self.n) - (self.n - 1) / 2
                seg = seg - t * (np.sum(t * seg) / np.sum(t * t))
        return np.asarray(np.fft.fft(seg * self.w, self.nfft), dtype=np.complex128)

    def fold(self, p: NDArray[np.float64]) -> NDArray[np.float64]:
        """FFT-order power to the PSD's bins: one-sided (doubled) or shifted."""
        if not self.one_sided:
            return np.fft.fftshift(p)
        m = self.nfft // 2 + 1
        p = p[:m].copy()
        p[1 : m - 1 if self.nfft % 2 == 0 else m] *= 2.0
        return p

    def frequencies(self, sample_rate: float) -> NDArray[np.float64]:
        if self.one_sided:
            return np.arange(self.nfft // 2 + 1, dtype=np.float64) * (sample_rate / self.nfft)
        return np.asarray(fft_frequencies(self.nfft, sample_rate, shifted=True), dtype=np.float64)


def _segments(
    samples: ArrayLike,
    sample_rate: float,
    nperseg: int | None,
    noverlap: int | None,
    window: str,
    one_sided: bool | None,
    beta: float | None,
    detrend: str,
    nfft: int | None,
) -> _Segments:
    x = _vector(samples, "samples")
    if detrend not in ("none", "constant", "linear"):
        raise ValueError('detrend must be "none", "constant" or "linear"')
    if not real(sample_rate, "sample_rate") > 0:
        raise ValueError("sample_rate must be positive and finite")
    is_complex = np.iscomplexobj(x)
    if one_sided is None:
        one_sided = not is_complex
    elif one_sided and is_complex:
        raise ValueError("a one-sided PSD needs real samples")
    n = x.size if nperseg is None else count(nperseg, "nperseg")
    if n < 1:
        raise ValueError("nperseg must be at least 1")
    if x.size < n:
        raise ValueError("fewer samples than nperseg")
    overlap = n // 2 if noverlap is None else count(noverlap, "noverlap")
    if not overlap < n:
        raise ValueError("noverlap must satisfy 0 <= noverlap < nperseg")
    step = n - overlap
    m = n if nfft is None else count(nfft, "nfft")
    if m < n:
        raise ValueError("nfft must be at least nperseg")
    w = _window_for_psd(window, n, beta)
    fm, k = _rate_split(sample_rate)
    scale = 1.0 / (fm * float(np.sum(w * w)))
    return _Segments(
        x, n, step, (x.size - n) // step + 1, w, scale, bool(one_sided), detrend, m, -k
    )


@dataclass(frozen=True)
class Coherence:
    """Magnitude-squared coherence per bin: one-sided for real input, shifted for complex
    (conventions: Coherence; ADR 0192, ADR 0197)."""

    frequencies: NDArray[np.float64]
    values: NDArray[np.float64]
    num_segments: int


def _cross_segments(
    x: ArrayLike,
    y: ArrayLike,
    sample_rate: float,
    nperseg: int | None,
    noverlap: int | None,
    window: str,
    beta: float | None,
    detrend: str,
    nfft: int | None,
    one_sided: bool | None = None,
) -> tuple[_Segments, NDArray[np.complex128], NDArray[np.float64], NDArray[np.float64], int, int]:
    """Welch's segments of ``x`` and ``y``: ``(segments, sum conj X Y, sum |X|^2, sum |Y|^2,
    ex, ey)`` on the one-sided bins for real input, or all bins in ``fftshift`` order for complex
    input or ``one_sided`` false (ADR 0192, ADR 0197). The sums are of ``x`` times ``2^-ex`` and
    ``y`` times ``2^-ey``, ``ex`` nonzero only past 2^+-200, so no product of four samples
    leaves the doubles (ADR 0655)."""
    a, b = sample_values(np.asarray(x), "x"), sample_values(np.asarray(y), "y")
    if a.shape != b.shape:
        raise ValueError("x and y must have the same shape")
    for v, what in ((a, "x"), (b, "y")):
        if not np.all(np.isfinite(v)):
            raise ValueError(f"{what} must be finite")
    is_complex = np.iscomplexobj(a) or np.iscomplexobj(b)
    if one_sided is None:
        one_sided = not is_complex
    elif one_sided and is_complex:
        raise ValueError("one-sided bins need real samples")
    ex, ey = _exponent_past_200(a), _exponent_past_200(b)
    a, b = _parts_ldexp(a, -ex), _parts_ldexp(b, -ey)
    gx = _segments(a, sample_rate, nperseg, noverlap, window, one_sided, beta, detrend, nfft)
    gy = _segments(b, sample_rate, nperseg, noverlap, window, one_sided, beta, detrend, nfft)
    sxy = np.zeros(gx.nfft, dtype=np.complex128)
    sxx = np.zeros(gx.nfft)
    syy = np.zeros(gx.nfft)
    for s in range(gx.count):
        fx = gx.spectrum(s)
        fy = gy.spectrum(s)
        sxy += np.conj(fx) * fy
        sxx += fx.real * fx.real + fx.imag * fx.imag
        syy += fy.real * fy.real + fy.imag * fy.imag
    if one_sided:
        m = gx.nfft // 2 + 1
        return gx, sxy[:m], sxx[:m], syy[:m], ex, ey
    return gx, np.fft.fftshift(sxy), np.fft.fftshift(sxx), np.fft.fftshift(syy), ex, ey


def _rate_split(sample_rate: float) -> tuple[float, int]:
    """``(m, k)`` with ``sample_rate = m 2^k``, ``k`` the rate's binary exponent when it is past
    +-200, else 0, so a density divided by ``m`` stays in the doubles and ``2^-k`` is applied in
    the final exact scaling (ADR 0899, ADR 0900)."""
    k = math.frexp(sample_rate)[1]
    if abs(k) <= 200:
        return float(sample_rate), 0
    return math.ldexp(sample_rate, -k), k


def _enbw_hz(w: NDArray[np.float64], sample_rate: float, n: int) -> float:
    """``enbw_bins fs / n`` with the rate's exponent split off, so ``enbw_bins fs`` cannot leave
    the doubles first (ADR 0901)."""
    fm, k = _rate_split(sample_rate)
    with np.errstate(over="ignore"):  # an ENBW past the largest double is +inf
        return float(np.ldexp(window_stats(w).enbw_bins * fm / n, k))


def _past_200_scaled(samples: ArrayLike) -> tuple[NDArray[Any], int]:
    """The samples times ``2^-e`` and ``e``, the exponent of their largest part when it is past
    +-200, else 0, so no squared sample leaves the doubles (ADR 0683)."""
    x = _vector(samples, "samples")
    e = _exponent_past_200(x) if x.size else 0
    return _parts_ldexp(x, -e), e


def _exponent_past_200(a: NDArray[Any]) -> int:
    """The exponent of the largest real or imaginary part of ``a`` when it is past +-200,
    else 0 (ADR 0655)."""
    e = _largest_exponent(np.concatenate([np.real(a).ravel(), np.imag(a).ravel()]))
    return e if abs(e) > 200 else 0


@dataclass(frozen=True)
class TransferFunction:
    """H1 frequency-response estimate per one-sided bin (conventions: Transfer function (H1);
    ADR 0193)."""

    frequencies: NDArray[np.float64]
    response: NDArray[np.complex128]
    num_segments: int


def transfer_function(
    x: ArrayLike,
    y: ArrayLike,
    sample_rate: float,
    *,
    nperseg: int | None = None,
    noverlap: int | None = None,
    window: str = "hann",
    beta: float | None = None,
    detrend: str = "none",
    nfft: int | None = None,
) -> TransferFunction:
    """H1 = ``sum conj(X) Y / sum |X|^2`` over Welch's segments, from input ``x`` to output ``y``;
    NaN where the input has no power (conventions: Transfer function (H1); ADR 0193)."""
    g, sxy, sxx, _, ex, ey = _cross_segments(
        x, y, sample_rate, nperseg, noverlap, window, beta, detrend, nfft
    )
    response = np.full(sxx.size, complex(math.nan, math.nan))
    pos = sxx > 0
    response[pos] = sxy[pos] / sxx[pos]
    response = _parts_ldexp(response, ey - ex)
    return TransferFunction(g.frequencies(float(sample_rate)), response, g.count)


@dataclass(frozen=True)
class CrossSpectralDensity:
    """Welch cross-spectral density per one-sided bin (conventions: Cross-spectral density;
    ADR 0194)."""

    frequencies: NDArray[np.float64]
    csd: NDArray[np.complex128]
    num_segments: int


def cross_spectral_density(
    x: ArrayLike,
    y: ArrayLike,
    sample_rate: float,
    *,
    nperseg: int | None = None,
    noverlap: int | None = None,
    window: str = "hann",
    one_sided: bool | None = None,
    beta: float | None = None,
    detrend: str = "none",
    nfft: int | None = None,
) -> CrossSpectralDensity:
    """``Pxy = sum conj(X) Y / (K fs sum w^2)`` over Welch's segments, scaled like ``welch_psd``:
    one-sided (doubled) for real input, two-sided and shifted for complex (conventions:
    Cross-spectral density; ADR 0194, ADR 0196)."""
    g, sxy, _, _, ex, ey = _cross_segments(
        x, y, sample_rate, nperseg, noverlap, window, beta, detrend, nfft, one_sided
    )
    csd = sxy * (g.scale / g.count)
    if g.one_sided:
        m = csd.size
        csd[1 : m - 1 if g.nfft % 2 == 0 else m] *= 2.0
    csd = _parts_ldexp(csd, ex + ey + g.scale_exp)
    return CrossSpectralDensity(g.frequencies(float(sample_rate)), csd, g.count)


def transfer_function_h2(
    x: ArrayLike,
    y: ArrayLike,
    sample_rate: float,
    *,
    nperseg: int | None = None,
    noverlap: int | None = None,
    window: str = "hann",
    beta: float | None = None,
    detrend: str = "none",
    nfft: int | None = None,
) -> TransferFunction:
    """H2 = ``sum |Y|^2 / sum conj(Y) X`` over Welch's segments, from input ``x`` to output ``y``;
    NaN where the cross-spectrum is 0 (conventions: Transfer function (H2); ADR 0195)."""
    g, sxy, _, syy, ex, ey = _cross_segments(
        x, y, sample_rate, nperseg, noverlap, window, beta, detrend, nfft
    )
    syx = np.conj(sxy)
    response = np.full(syy.size, complex(math.nan, math.nan))
    pos = (syx.real != 0) | (syx.imag != 0)
    response[pos] = syy[pos] / syx[pos]
    response = _parts_ldexp(response, ey - ex)
    return TransferFunction(g.frequencies(float(sample_rate)), response, g.count)


def welch_dof(
    nperseg: int,
    noverlap: int,
    num_segments: int,
    *,
    window: str = "hann",
    beta: float | None = None,
) -> float:
    """Welch's equivalent degrees of freedom ``2K / (1 + 2 sum (1 - l/K) rho(l)^2)`` of ``K``
    overlapped segments (conventions: Welch degrees of freedom; ADR 0200)."""
    n = count(nperseg, "nperseg")
    if n < 1:
        raise ValueError("nperseg must be at least 1")
    overlap = count(noverlap, "noverlap")
    if not overlap < n:
        raise ValueError("noverlap must satisfy 0 <= noverlap < nperseg")
    k = count(num_segments, "num_segments")
    if k < 1:
        raise ValueError("num_segments must be at least 1")
    w = _window_for_psd(window, n, beta)
    step = n - overlap
    energy = float(np.sum(w * w))
    total = 0.0
    for lag in range(1, k):
        shift = lag * step
        if shift >= n:
            break
        rho = float(np.sum(w[: n - shift] * w[shift:])) / energy
        total += (1.0 - lag / k) * rho * rho
    return 2.0 * k / (1.0 + 2.0 * total)


def _gamma_pq(a: float, x: float) -> tuple[float, float]:
    """The regularized incomplete gammas ``(P(a, x), Q(a, x))``, ``a > 0``, ``x >= 0``: the
    power series below ``a + 1``, else Lentz's continued fraction for ``Q`` (ADR 0201)."""
    if x <= 0.0:
        return 0.0, 1.0
    log_pre = a * math.log(x) - x - math.lgamma(a)
    if x < a + 1.0:
        term = total = 1.0 / a
        n = 0
        while abs(term) > abs(total) * 1e-17 and n < 100000:
            n += 1
            term *= x / (a + n)
            total += term
        p = total * math.exp(log_pre)
        return p, 1.0 - p
    tiny = 1e-300
    b = x + 1.0 - a
    c = 1.0 / tiny
    d = 1.0 / b
    h = d
    for i in range(1, 100000):
        an = -i * (i - a)
        b += 2.0
        d = an * d + b
        d = tiny if abs(d) < tiny else d
        c = b + an / c
        c = tiny if abs(c) < tiny else c
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 1e-16:
            break
    q = math.exp(log_pre) * h
    return 1.0 - q, q


_ZETA = (
    1.6449340668482264,
    1.2020569031595942,
    1.0823232337111381,
    1.0369277551433699,
    1.0173430619844491,
    1.0083492773819228,
    1.0040773561979443,
    1.0020083928260822,
)


def _lgamma1p(a: float) -> float:
    """``ln Gamma(1 + a)``, by its Taylor series ``-gamma a + sum (-1)^k zeta(k) a^k / k`` below
    0.01, where ``math.lgamma`` keeps only absolute accuracy."""
    if a >= 0.01:
        return math.lgamma(1.0 + a)
    total = 0.0
    for k in range(9, 1, -1):
        total += (-1) ** k * _ZETA[k - 2] * a**k / k
    return total - 0.5772156649015329 * a


def _chi2_quantile(p: float, dof: float) -> float:
    """The chi-squared quantile ``2y`` with ``P(dof/2, y) = p``, safeguarded Newton (ADR 0201);
    Cornish-Fisher from 10^5 degrees of freedom, and the small-``y`` closed form below 1e-20."""
    if dof >= 1e5:
        z = 0.0 if p == 0.5 else math.sqrt(_chi2_quantile(abs(2.0 * p - 1.0), 1.0))
        z = z if p >= 0.5 else -z
        r, z2 = math.sqrt(2.0 / dof), z * z
        ratio = (
            1.0
            + z * r
            + (2.0 / 3.0) * (z2 - 1.0) / dof
            + (z2 * z - 7.0 * z) * r / (18.0 * dof)
            - (6.0 * z2 * z2 + 14.0 * z2 - 32.0) / (405.0 * dof * dof)
            + (9.0 * z2 * z2 * z + 256.0 * z2 * z - 433.0 * z) * r / (9720.0 * dof * dof)
        )
        return dof * ratio
    # P(a, y) = y^a / Gamma(a + 1) (1 + O(y)): below 1e-20 this is the quantile to double precision,
    # and 0 when it underflows.
    y0 = math.exp(2.0 * (math.log(p) + _lgamma1p(0.5 * dof)) / dof)
    if y0 < 1e-20:
        return 2.0 * y0
    a = dof / 2.0
    upper = p > 0.5

    def g(y: float) -> float:
        lo_tail, hi_tail = _gamma_pq(a, y)
        return (1.0 - p) - hi_tail if upper else lo_tail - p

    lo, hi = 0.0, max(a, 1.0)
    while g(hi) < 0.0:
        lo, hi = hi, hi * 2.0
    y = 0.5 * (lo + hi)
    lg = math.lgamma(a)
    for _ in range(400):
        v = g(y)
        if v == 0.0:
            break
        if v < 0.0:
            lo = y
        else:
            hi = y
        dens = math.exp((a - 1.0) * math.log(y) - y - lg)
        yn = y - v / dens if dens > 0.0 else 0.5 * (lo + hi)
        if not lo < yn < hi:
            yn = 0.5 * (lo + hi)
        if abs(yn - y) <= 1e-15 * yn or hi - lo <= 1e-15 * hi:
            y = yn
            break
        y = yn
    return 2.0 * y


@dataclass(frozen=True)
class PsdConfidenceInterval:
    """Lower and upper confidence limits of a PSD (conventions: PSD confidence interval;
    ADR 0201)."""

    lower: NDArray[np.float64]
    upper: NDArray[np.float64]


def psd_confidence_interval(
    psd: ArrayLike, dof: float, confidence: float = 0.95
) -> PsdConfidenceInterval:
    """``nu P / q((1 + c)/2)`` and ``nu P / q((1 - c)/2)`` with chi-squared quantiles ``q`` of
    ``dof`` degrees of freedom (conventions: PSD confidence interval; ADR 0201)."""
    p = np.asarray(psd)
    if p.ndim != 1 or np.iscomplexobj(p):
        raise ValueError("psd must be a one-dimensional real array")
    p = real_values(p, "psd")
    if not np.all(np.isfinite(p)) or np.any(p < 0):
        raise ValueError("psd must be finite and non-negative")
    nu = real(dof, "dof")
    if not nu > 0:
        raise ValueError("dof must be positive")
    c = real(confidence, "confidence")
    if not 0.0 < c < 1.0:
        raise ValueError("confidence must be strictly between 0 and 1")
    # P (nu/q), so nu P cannot overflow; a quantile that underflows to 0 gives inf, and 0 for P = 0.
    q_hi = _chi2_quantile(0.5 * (1.0 + c), nu)
    q_lo = _chi2_quantile(0.5 * (1.0 - c), nu)

    def bound(q: float) -> NDArray[np.float64]:
        out = np.zeros(p.shape)
        np.multiply(p, math.inf if q == 0.0 else nu / q, out=out, where=p > 0)
        return out

    return PsdConfidenceInterval(bound(q_hi), bound(q_lo))


@dataclass(frozen=True)
class CoherenceConfidenceInterval:
    """Lower and upper confidence limits of a coherence (conventions: Coherence confidence
    interval; ADR 0202)."""

    lower: NDArray[np.float64]
    upper: NDArray[np.float64]


def coherence_confidence_interval(
    coherence: ArrayLike, num_segments: int, confidence: float = 0.95
) -> CoherenceConfidenceInterval:
    """``tanh(atanh(sqrt g2) -/+ z / sqrt(2K - 2))^2``, the lower limit clipped at 0; an
    approximation, poor for small ``K`` (conventions: Coherence confidence interval; ADR 0202)."""
    g2 = np.asarray(coherence)
    if g2.ndim != 1 or np.iscomplexobj(g2):
        raise ValueError("coherence must be a one-dimensional real array")
    g2 = real_values(g2, "coherence")
    if not np.all(np.isfinite(g2)) or np.any(g2 < 0) or np.any(g2 > 1):
        raise ValueError("coherence must be finite and in [0, 1]")
    k = count(num_segments, "num_segments")
    if k < 2:
        raise ValueError("num_segments must be at least 2")
    c = real(confidence, "confidence")
    if not 0.0 < c < 1.0:
        raise ValueError("confidence must be strictly between 0 and 1")
    s = math.sqrt(_chi2_quantile(c, 1.0)) / math.sqrt(2.0 * k - 2.0)
    one = g2 == 1.0
    with np.errstate(divide="ignore"):
        t = np.arctanh(np.sqrt(np.where(one, 0.0, g2)))
    lower = np.where(one, 1.0, np.maximum(0.0, np.tanh(t - s)) ** 2)
    upper = np.where(one, 1.0, np.tanh(t + s) ** 2)
    return CoherenceConfidenceInterval(lower, upper)


def coherence_threshold(num_segments: int, alpha: float = 0.05) -> float:
    """``1 - alpha^(1/(K-1))``: the coherence that independent Gaussian signals exceed with
    probability ``alpha`` over ``K`` independent segments; overlap is not corrected for
    (conventions: Coherence threshold; ADR 0199)."""
    k = count(num_segments, "num_segments")
    if k < 2:
        raise ValueError("num_segments must be at least 2")
    a = real(alpha, "alpha")
    if not 0.0 < a < 1.0:
        raise ValueError("alpha must be strictly between 0 and 1")
    return 1.0 - math.pow(a, 1.0 / (k - 1))


@dataclass(frozen=True)
class CoherentOutputPower:
    """The output PSD split by the coherence (conventions: Coherent output power; ADR 0198)."""

    frequencies: NDArray[np.float64]
    coherent: NDArray[np.float64]
    noncoherent: NDArray[np.float64]
    num_segments: int


def coherent_output_power(
    x: ArrayLike,
    y: ArrayLike,
    sample_rate: float,
    *,
    nperseg: int | None = None,
    noverlap: int | None = None,
    window: str = "hann",
    beta: float | None = None,
    detrend: str = "none",
    nfft: int | None = None,
) -> CoherentOutputPower:
    """``gamma^2 Pyy`` and ``(1 - gamma^2) Pyy`` on the ``welch_psd(y)`` bins, with ``gamma^2``
    taken as 0 where an auto-spectrum is 0 (conventions: Coherent output power; ADR 0198)."""
    g, sxy, sxx, syy, _, ey = _cross_segments(
        x, y, sample_rate, nperseg, noverlap, window, beta, detrend, nfft
    )
    pyy = syy * (g.scale / g.count)
    if g.one_sided:
        m = pyy.size
        pyy[1 : m - 1 if g.nfft % 2 == 0 else m] *= 2.0
    d = sxx * syy
    gamma = np.zeros(pyy.size)
    pos = d > 0
    gamma[pos] = np.minimum(1.0, (sxy.real[pos] ** 2 + sxy.imag[pos] ** 2) / d[pos])
    coherent = gamma * pyy
    noncoherent = _parts_ldexp(pyy - coherent, 2 * ey + g.scale_exp)
    coherent = _parts_ldexp(coherent, 2 * ey + g.scale_exp)
    return CoherentOutputPower(g.frequencies(float(sample_rate)), coherent, noncoherent, g.count)


def coherence(
    x: ArrayLike,
    y: ArrayLike,
    sample_rate: float,
    *,
    nperseg: int | None = None,
    noverlap: int | None = None,
    window: str = "hann",
    beta: float | None = None,
    detrend: str = "none",
    nfft: int | None = None,
) -> Coherence:
    """``min(1, |Sxy|^2/(Sxx Syy))`` over Welch's segments of ``x`` and ``y``, NaN where an
    auto-spectrum is 0 (conventions: Coherence; ADR 0192)."""
    gx, sxy, sxx, syy, _, _ = _cross_segments(
        x, y, sample_rate, nperseg, noverlap, window, beta, detrend, nfft
    )
    m = sxx.size
    d = sxx * syy
    num = sxy.real * sxy.real + sxy.imag * sxy.imag
    values = np.full(m, np.nan)
    pos = d > 0
    values[pos] = np.minimum(1.0, num[pos] / d[pos])
    return Coherence(gx.frequencies(float(sample_rate)), values, gx.count)


@dataclass(frozen=True, eq=False)
class SpectralKurtosis:
    """Spectral kurtosis per bin: one-sided for real input, shifted for complex (conventions:
    Spectral kurtosis; ADR 0918)."""

    frequencies: NDArray[np.float64]
    values: NDArray[np.float64]
    num_segments: int


def spectral_kurtosis(
    samples: ArrayLike,
    sample_rate: float,
    *,
    nperseg: int | None = None,
    noverlap: int | None = None,
    window: str = "hann",
    beta: float | None = None,
    detrend: str = "none",
    nfft: int | None = None,
) -> SpectralKurtosis:
    """``S sum |X_s|^4 / (sum |X_s|^2)^2 - 2`` per bin over Welch's ``S`` segments, NaN where
    ``sum |X_s|^2`` is 0 (conventions: Spectral kurtosis; ADR 0918): 0 for complex Gaussian
    noise, -1 for a steady tone, large for impulsive noise; 1 at DC and Nyquist for real
    Gaussian noise."""
    x = _vector(samples, "samples")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    # the ratio does not change with a power-of-two scale (ADR 0655)
    x = _parts_ldexp(x, -_exponent_past_200(x))
    g = _segments(x, sample_rate, nperseg, noverlap, window, None, beta, detrend, nfft)
    p2 = np.zeros(g.nfft)
    p4 = np.zeros(g.nfft)
    for s in range(g.count):
        z = g.spectrum(s)
        q = z.real * z.real + z.imag * z.imag
        p2 += q
        p4 += q * q
    if g.one_sided:
        m = g.nfft // 2 + 1
        p2, p4 = p2[:m], p4[:m]
    else:
        p2, p4 = np.fft.fftshift(p2), np.fft.fftshift(p4)
    values = np.full(p2.size, np.nan)
    pos = p2 > 0
    values[pos] = g.count * p4[pos] / (p2[pos] * p2[pos]) - 2
    return SpectralKurtosis(g.frequencies(float(sample_rate)), values, g.count)


def welch_psd(
    samples: ArrayLike,
    sample_rate: float,
    *,
    nperseg: int | None = None,
    noverlap: int | None = None,
    window: str = "hann",
    one_sided: bool | None = None,
    beta: float | None = None,
    detrend: str = "none",
    average: str = "mean",
    nfft: int | None = None,
) -> SpectralDensity:
    """Welch PSD: mean (or bias-corrected median) of ``|FFT(w*segment)|^2 / (fs*sum(w^2))`` over
    overlapping, optionally detrended and zero-padded segments."""
    x, e = _past_200_scaled(samples)
    g = _segments(x, sample_rate, nperseg, noverlap, window, one_sided, beta, detrend, nfft)
    if average not in ("mean", "median"):
        raise ValueError('average must be "mean" or "median"')
    # a density past the doubles is +inf, without a warning (ADR 0683)
    with np.errstate(over="ignore"):
        if average == "mean":
            acc = np.zeros(g.nfft)
            for s in range(g.count):
                acc += g.power(s)
            two_sided = acc * (g.scale / g.count)
        else:
            rows = np.array([g.power(s) for s in range(g.count)])
            two_sided = np.median(rows, axis=0) * (g.scale / _median_bias(g.count))
        psd = np.asarray(g.fold(two_sided), dtype=np.float64)
    return SpectralDensity(
        frequencies=g.frequencies(sample_rate),
        psd=_power_rescaled(psd, e, g.scale_exp),
        sample_rate=float(sample_rate),
        nperseg=g.n,
        num_segments=g.count,
        one_sided=g.one_sided,
        bin_width=sample_rate / g.nfft,
        enbw_hz=_enbw_hz(g.w, sample_rate, g.n),
        nfft=g.nfft,
    )


@dataclass(frozen=True)
class TaperSet:
    """DPSS (Slepian) tapers, one per row, and the fraction of each one's energy in ``[-W, W]``;
    see docs/conventions.md (Spectra, DPSS tapers)."""

    tapers: NDArray[np.float64]
    concentrations: NDArray[np.float64]


def dpss_tapers(length: int, half_bandwidth: float, num_tapers: int | None = None) -> TaperSet:
    """The ``num_tapers`` discrete prolate spheroidal sequences of ``length`` samples most
    concentrated in ``[-W, W]``, ``W = half_bandwidth/length`` (conventions: Spectra, DPSS tapers;
    ADR 0078)."""
    n = count(length, "length")
    if n < 1:
        raise ValueError("length must be at least 1")
    nw, k = _taper_args(n, half_bandwidth, num_tapers)
    tapers = _dpss(n, nw / n, k)
    return TaperSet(tapers, _concentrations(tapers, nw / n))


def _concentrations(tapers: NDArray[np.float64], w: float) -> NDArray[np.float64]:
    n = tapers.shape[1]
    lag = np.arange(1, n)
    sinc = np.sin(2 * math.pi * w * lag) / (math.pi * lag)
    # each autocorrelation r_d by an FFT of length >= 2N, exact up to rounding
    r = np.fft.irfft(np.abs(np.fft.rfft(tapers, 2 * n, axis=1)) ** 2, 2 * n, axis=1)[:, :n]
    return np.asarray(2 * w * r[:, 0] + 2 * (r[:, 1:] @ sinc), dtype=np.float64)


def _dpss(n: int, w: float, k: int) -> NDArray[np.float64]:
    cw = math.cos(2 * math.pi * w)
    d = [((n - 1) / 2 - i) ** 2 * cw for i in range(n)]
    e = [0.0] + [i * (n - i) / 2 for i in range(1, n)]  # e[i] couples i - 1 and i
    rows: list[list[float]] = []
    for j in range(k):
        theta = _tridiagonal_eigenvalue(d, e, n - 1 - j)
        rows.append(_inverse_iteration(d, e, theta, j, rows))
    return np.array(rows, dtype=np.float64).reshape(k, n)


def _taper_args(n: int, half_bandwidth: float, num_tapers: int | None) -> tuple[float, int]:
    nw = real(half_bandwidth, "half_bandwidth")
    if not 0 < nw < n / 2:
        raise ValueError("half_bandwidth must be above 0 and below length/2")
    k = max(1, math.floor(2 * nw) - 1) if num_tapers is None else count(num_tapers, "num_tapers")
    if not 1 <= k <= n:
        raise ValueError("num_tapers must be between 1 and length")
    return nw, k


def _sturm(d: list[float], e: list[float], x: float) -> int:
    """How many eigenvalues of the tridiagonal matrix are below ``x``."""
    below = 0
    q = 1.0
    tiny = 1e-300
    for i in range(len(d)):
        q = d[i] - x - (e[i] * e[i] / q if i else 0.0)
        if q == 0.0:
            q = -tiny
        if q < 0:
            below += 1
    return below


def _tridiagonal_eigenvalue(d: list[float], e: list[float], index: int) -> float:
    """The ``index``-th smallest eigenvalue (from 0), by bisection on the Sturm count."""
    lo = min(d[i] - abs(e[i]) - (abs(e[i + 1]) if i + 1 < len(d) else 0.0) for i in range(len(d)))
    hi = max(d[i] + abs(e[i]) + (abs(e[i + 1]) if i + 1 < len(d) else 0.0) for i in range(len(d)))
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if mid in (lo, hi):
            break
        if _sturm(d, e, mid) > index:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def _inverse_iteration(
    d: list[float], e: list[float], theta: float, k: int, earlier: list[list[float]]
) -> list[float]:
    """The unit eigenvector for ``theta``, with the sign rule for taper ``k``."""
    n = len(d)
    mid = (n - 1) / 2
    v = [1.0 if k % 2 == 0 else mid - i for i in range(n)]
    scale = max(max(abs(x) for x in d), max(abs(x) for x in e), 1.0)
    for _ in range(4):
        v = _shifted_solve(d, e, theta, v, scale)
        for u in earlier:  # against rounding drift toward a neighbor
            dot = sum(a * b for a, b in zip(u, v, strict=True))
            v = [a - dot * b for a, b in zip(v, u, strict=True)]
        norm = math.sqrt(sum(x * x for x in v))
        v = [x / norm for x in v]
    wt = [1.0 if k % 2 == 0 else mid - i for i in range(n)]
    sign = sum(a * x for a, x in zip(wt, v, strict=True))
    if abs(sign) <= 1e-12 * sum(abs(a * x) for a, x in zip(wt, v, strict=True)):
        sign = max(v[: (n + 1) // 2], key=abs)  # the sum is a rounding residue (ADR 0886)
    return [-x for x in v] if sign < 0 else v


def _shifted_solve(
    d: list[float], e: list[float], theta: float, b: list[float], scale: float
) -> list[float]:
    """``(T - theta I) x = b`` by Gaussian elimination with partial pivoting (as LAPACK's gttrf);
    a zero pivot is replaced by a tiny one, as inverse iteration wants."""
    n = len(d)
    eps = 2.0**-52 * scale
    dd = [d[i] - theta for i in range(n)]
    du = [e[i + 1] for i in range(n - 1)] + [0.0]  # row i, column i + 1
    dl = [e[i + 1] for i in range(n - 1)]  # row i + 1, column i
    du2 = [0.0] * n  # row i, column i + 2, after a swap
    y = list(b)
    for i in range(n - 1):
        if abs(dd[i]) >= abs(dl[i]):
            if dd[i] == 0.0:
                dd[i] = eps
            f = dl[i] / dd[i]
            dd[i + 1] -= f * du[i]
            y[i + 1] -= f * y[i]
        else:
            f = dd[i] / dl[i]
            dd[i] = dl[i]
            t = du[i]
            du[i] = dd[i + 1]
            dd[i + 1] = t - f * dd[i + 1]
            du2[i] = du[i + 1]
            du[i + 1] = -f * du[i + 1]
            y[i], y[i + 1] = y[i + 1], y[i] - f * y[i + 1]
    if dd[n - 1] == 0.0:
        dd[n - 1] = eps
    x = [0.0] * n
    for i in range(n - 1, -1, -1):
        s = y[i]
        if i + 1 < n:
            s -= du[i] * x[i + 1]
        if i + 2 < n:
            s -= du2[i] * x[i + 2]
        x[i] = s / dd[i]
    return x


def multitaper_psd(
    samples: ArrayLike,
    sample_rate: float,
    half_bandwidth: float,
    *,
    num_tapers: int | None = None,
    one_sided: bool | None = None,
    nfft: int | None = None,
    adaptive: bool = False,
) -> SpectralDensity:
    """Thomson's multitaper PSD: the mean of the periodograms of the whole input under the DPSS
    tapers, in the Welch scaling, or with ``adaptive`` Thomson's adaptive weights (conventions:
    Spectra, Multitaper PSD; ADRs 0078, 0079)."""
    adaptive = flag(adaptive, "adaptive")
    x = _vector(samples, "samples")
    if not real(sample_rate, "sample_rate") > 0:
        raise ValueError("sample_rate must be positive and finite")
    is_complex = np.iscomplexobj(x)
    if one_sided is None:
        one_sided = not is_complex
    elif one_sided and is_complex:
        raise ValueError("a one-sided PSD needs real samples")
    n = x.size
    if n < 1:
        raise ValueError("samples needs at least 1")
    m = n if nfft is None else count(nfft, "nfft")
    if m < n:
        raise ValueError("nfft must be at least the input length")
    nw, k = _taper_args(n, half_bandwidth, num_tapers)
    tapers = _dpss(n, nw / n, k)
    # Both estimates run on the samples times 2^-e, and the PSD is times 2^(2e) at the end; the
    # adaptive weights see only ratios, so they run without fs too (ADR 0662, ADR 0683).
    top = max(float(np.max(np.abs(x.real))), float(np.max(np.abs(x.imag))))
    shift = math.frexp(top)[1] - 1 if 0 < top < math.inf else 0
    xs = (
        np.ldexp(x.real, -shift) + 1j * np.ldexp(x.imag, -shift)
        if is_complex
        else np.ldexp(x, -shift)
    )
    fm, kr = _rate_split(sample_rate)
    if adaptive:
        eigen = np.array([np.abs(np.fft.fft(v * xs, m)) ** 2 for v in tapers])
        lam = _concentrations(tapers, nw / n)
        noise = float(np.sum(np.abs(xs) ** 2)) / n
        two = _power_rescaled(_adaptive(eigen, lam, noise) / fm, shift, -kr)
    else:
        eigen = np.array([np.abs(np.fft.fft(v * xs, m)) ** 2 / fm for v in tapers])
        two = _power_rescaled(np.sum(eigen, axis=0) / k, shift, -kr)
    g = _Segments(x, n, n, 1, tapers[0], 1.0, bool(one_sided), "none", m)
    return SpectralDensity(
        frequencies=g.frequencies(sample_rate),
        psd=np.asarray(g.fold(two), dtype=np.float64),
        sample_rate=float(sample_rate),
        nperseg=n,
        num_segments=k,
        one_sided=bool(one_sided),
        bin_width=sample_rate / m,
        enbw_hz=2 * nw / n * sample_rate,
        nfft=m,
    )


@dataclass(frozen=True)
class HarmonicFTest:
    """Thomson's harmonic F-test per bin: line amplitudes, F statistics with 2 and
    ``2*num_tapers - 2`` degrees of freedom, and their p-values; see docs/conventions.md (Spectra,
    Harmonic F-test)."""

    frequencies: NDArray[np.float64]
    amplitudes: NDArray[np.complex128]
    f_statistic: NDArray[np.float64]
    p_values: NDArray[np.float64]
    num_tapers: int


def _unit_scaled(
    x: NDArray[np.complex128] | NDArray[np.float64],
) -> tuple[NDArray[np.complex128] | NDArray[np.float64], int]:
    """``x / 2^e`` and ``e``, the exponent of the largest part, so that no square of a sample
    underflows or overflows; ``e = 0`` for all-zero samples (ADR 0682)."""
    top = float(np.max(np.maximum(np.abs(x.real), np.abs(x.imag)), initial=0.0))
    e = 0 if top == 0 else math.frexp(top)[1] - 1
    if np.iscomplexobj(x):
        return np.ldexp(x.real, -e) + 1j * np.ldexp(x.imag, -e), e
    return np.ldexp(x, -e), e


def yule_walker_psd(
    samples: ArrayLike,
    sample_rate: float,
    order: int,
    *,
    nfft: int | None = None,
    one_sided: bool | None = None,
) -> SpectralDensity:
    """The Yule-Walker AR PSD ``sigma^2 / (fs |A|^2)`` from the biased autocorrelation and
    Levinson-Durbin, folded as Welch (conventions: Yule-Walker AR PSD; ADR 0203)."""
    from .dsp import autocorrelation, levinson

    x = _vector(samples, "samples")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    if not real(sample_rate, "sample_rate") > 0:
        raise ValueError("sample_rate must be positive and finite")
    is_complex = np.iscomplexobj(x)
    if one_sided is None:
        one_sided = not is_complex
    elif one_sided and is_complex:
        raise ValueError("a one-sided PSD needs real samples")
    n = x.size
    p = count(order, "order")
    if p < 1:
        raise ValueError("order must be at least 1")
    if p >= n:
        raise ValueError("order must be below the input length")
    m = n if nfft is None else count(nfft, "nfft")
    if m < p + 1:
        raise ValueError("nfft must be at least order + 1")
    z, e = _unit_scaled(x)
    fit = levinson(autocorrelation(z, p), p)
    spectrum = np.fft.fft(fit.coefficients, m)
    fm, kr = _rate_split(sample_rate)
    with np.errstate(over="ignore"):  # a density past the largest double is +inf
        two = np.ldexp(fit.error / (fm * (spectrum.real**2 + spectrum.imag**2)), 2 * e - kr)
    g = _Segments(x, n, n, 1, np.ones(n), 1.0, bool(one_sided), "none", m)
    return SpectralDensity(
        frequencies=g.frequencies(sample_rate),
        psd=np.asarray(g.fold(two), dtype=np.float64),
        sample_rate=float(sample_rate),
        nperseg=n,
        num_segments=1,
        one_sided=bool(one_sided),
        bin_width=sample_rate / m,
        enbw_hz=sample_rate / n,
        nfft=m,
    )


def burg_psd(
    samples: ArrayLike,
    sample_rate: float,
    order: int,
    *,
    nfft: int | None = None,
    one_sided: bool | None = None,
) -> SpectralDensity:
    """Burg's AR PSD ``sigma^2 / (fs |A|^2)``, the reflection coefficients fitted to the forward
    and backward errors, folded as Welch (conventions: Burg AR PSD; ADR 0204)."""
    x = _vector(samples, "samples")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    if not real(sample_rate, "sample_rate") > 0:
        raise ValueError("sample_rate must be positive and finite")
    is_complex = np.iscomplexobj(x)
    if one_sided is None:
        one_sided = not is_complex
    elif one_sided and is_complex:
        raise ValueError("a one-sided PSD needs real samples")
    n = x.size
    p = count(order, "order")
    if p < 1:
        raise ValueError("order must be at least 1")
    if p >= n:
        raise ValueError("order must be below the input length")
    m = n if nfft is None else count(nfft, "nfft")
    if m < p + 1:
        raise ValueError("nfft must be at least order + 1")
    from .dsp import burg

    z, e = _unit_scaled(x)
    fit = burg(z, p)
    spectrum = np.fft.fft(fit.coefficients, m)
    fm, kr = _rate_split(sample_rate)
    with np.errstate(over="ignore"):  # a density past the largest double is +inf
        two = np.ldexp(fit.error / (fm * (spectrum.real**2 + spectrum.imag**2)), 2 * e - kr)
    g = _Segments(x, n, n, 1, np.ones(n), 1.0, bool(one_sided), "none", m)
    return SpectralDensity(
        frequencies=g.frequencies(sample_rate),
        psd=np.asarray(g.fold(two), dtype=np.float64),
        sample_rate=float(sample_rate),
        nperseg=n,
        num_segments=1,
        one_sided=bool(one_sided),
        bin_width=sample_rate / m,
        enbw_hz=sample_rate / n,
        nfft=m,
    )


def blackman_tukey_psd(
    samples: ArrayLike,
    sample_rate: float,
    max_lag: int,
    *,
    window: str = "hann",
    beta: float | None = None,
    nfft: int | None = None,
    one_sided: bool | None = None,
) -> SpectralDensity:
    """The Blackman-Tukey correlogram ``Re sum w_l r_l e^(-2 pi i l k/M) / fs`` over lags
    ``|l| <= max_lag``, ``r`` the biased autocorrelation and ``w`` the symmetric named window of
    length ``2 max_lag + 1``, folded as Welch (conventions: Blackman-Tukey PSD; ADR 0681)."""
    from .dsp import autocorrelation

    x = _vector(samples, "samples")
    if x.size == 0:
        raise ValueError("samples must not be empty")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    if not real(sample_rate, "sample_rate") > 0:
        raise ValueError("sample_rate must be positive and finite")
    is_complex = np.iscomplexobj(x)
    if one_sided is None:
        one_sided = not is_complex
    elif one_sided and is_complex:
        raise ValueError("a one-sided PSD needs real samples")
    n = x.size
    lag = count(max_lag, "max_lag")
    if lag > n - 1:
        raise ValueError("max_lag must be at most len(samples) - 1")
    w = _window_by_name(window, 2 * lag + 1, symmetric=True, beta=beta)
    m = 2 * lag + 1 if nfft is None else count(nfft, "nfft")
    if m < 2 * lag + 1:
        raise ValueError("nfft must be at least 2 max_lag + 1")
    top = float(np.max(np.maximum(np.abs(x.real), np.abs(x.imag))))
    e = 0 if top == 0 else math.frexp(top)[1] - 1
    z = np.ldexp(x.real, -e) + 1j * np.ldexp(x.imag, -e) if is_complex else np.ldexp(x, -e)
    r = autocorrelation(z, lag)
    v = np.zeros(m, dtype=np.complex128)
    v[: lag + 1] = w[lag:] * r
    v[m - lag :] = w[:lag] * np.conj(r[lag:0:-1])
    fm, kr = _rate_split(sample_rate)
    with np.errstate(over="ignore"):  # a density past the largest double is +inf
        two = np.ldexp(np.fft.fft(v).real / fm, 2 * e - kr)
    g = _Segments(x, n, n, 1, np.ones(n), 1.0, bool(one_sided), "none", m)
    return SpectralDensity(
        frequencies=g.frequencies(sample_rate),
        psd=np.asarray(g.fold(two), dtype=np.float64),
        sample_rate=float(sample_rate),
        nperseg=n,
        num_segments=1,
        one_sided=bool(one_sided),
        bin_width=sample_rate / m,
        enbw_hz=sample_rate * float(w[lag]) / float(np.sum(w)),
        nfft=m,
    )


def covariance_method_psd(
    samples: ArrayLike,
    sample_rate: float,
    order: int,
    *,
    modified: bool = False,
    nfft: int | None = None,
    one_sided: bool | None = None,
) -> SpectralDensity:
    """The covariance-method AR PSD ``sigma^2 / (fs |A|^2)``, the coefficients fitted in least
    squares to the forward prediction errors (and the backward ones with ``modified``), folded as
    Welch (conventions: covariance-method AR PSD; ADR 0680)."""
    modified = flag(modified, "modified")
    x = _vector(samples, "samples")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    if not real(sample_rate, "sample_rate") > 0:
        raise ValueError("sample_rate must be positive and finite")
    is_complex = np.iscomplexobj(x)
    if one_sided is None:
        one_sided = not is_complex
    elif one_sided and is_complex:
        raise ValueError("a one-sided PSD needs real samples")
    n = x.size
    p = count(order, "order")
    if p < 1:
        raise ValueError("order must be at least 1")
    rows = (n - p) * (2 if modified else 1)
    if rows <= p:
        raise ValueError("there must be more prediction errors than order")
    m = n if nfft is None else count(nfft, "nfft")
    if m < p + 1:
        raise ValueError("nfft must be at least order + 1")
    top = float(np.max(np.maximum(np.abs(x.real), np.abs(x.imag))))
    if top == 0:
        raise ValueError("the error energy is 0")
    e = math.frexp(top)[1] - 1
    z = np.ldexp(x.real, -e) + 1j * np.ldexp(x.imag, -e) if is_complex else np.ldexp(x, -e)
    y = z[np.arange(p, n)[:, None] - np.arange(1, p + 1)[None, :]]
    t = -z[p:]
    if modified:
        y = np.vstack([y, z[np.arange(n - p)[:, None] + np.arange(1, p + 1)[None, :]].conj()])
        t = np.concatenate([t, -z[: n - p].conj()])
    q, r = np.linalg.qr(y)
    if np.any(np.diag(r) == 0):
        raise ValueError("the prediction equations have rank below order")
    c = np.linalg.solve(r, q.conj().T @ t)
    if not np.all(np.isfinite(c)):
        raise ValueError("the prediction equations have rank below order")
    res = y @ c - t
    energy = float(np.sum(res.real**2 + res.imag**2))
    if energy == 0:
        raise ValueError("the error energy is 0")
    spectrum = np.fft.fft(np.concatenate([[1.0], c]), m)
    with np.errstate(over="ignore"):  # an infinite |A|^2 gives a density of 0
        den = spectrum.real**2 + spectrum.imag**2
    if np.any(den == 0):
        raise ValueError("the filter must not vanish on a frequency bin")
    fm, kr = _rate_split(sample_rate)
    with np.errstate(over="ignore"):  # a density past the largest double is +inf
        two = np.ldexp(energy / rows / (fm * den), 2 * e - kr)
    g = _Segments(x, n, n, 1, np.ones(n), 1.0, bool(one_sided), "none", m)
    return SpectralDensity(
        frequencies=g.frequencies(sample_rate),
        psd=np.asarray(g.fold(two), dtype=np.float64),
        sample_rate=float(sample_rate),
        nperseg=n,
        num_segments=1,
        one_sided=bool(one_sided),
        bin_width=sample_rate / m,
        enbw_hz=sample_rate / n,
        nfft=m,
    )


def ar_psd(
    coefficients: ArrayLike,
    error: float,
    sample_rate: float,
    nfft: int,
    *,
    one_sided: bool | None = None,
) -> SpectralDensity:
    """The PSD ``sigma^2 / (fs |A|^2)`` of a given AR model on ``nfft`` bins, folded as Welch
    (conventions: AR model PSD; ADR 0223)."""
    a = _vector(coefficients, "coefficients")
    if a.size == 0:
        raise ValueError("coefficients must not be empty")
    if not np.all(np.isfinite(a)):
        raise ValueError("coefficients must be finite")
    if a[0] != 1:
        raise ValueError("coefficients[0] must be 1")
    e = real(error, "error")
    if not (e > 0 and math.isfinite(e)):
        raise ValueError("error must be positive and finite")
    if not real(sample_rate, "sample_rate") > 0:
        raise ValueError("sample_rate must be positive and finite")
    is_complex = np.iscomplexobj(a)
    if one_sided is None:
        one_sided = not is_complex
    elif one_sided and is_complex:
        raise ValueError("a one-sided PSD needs real coefficients")
    m = count(nfft, "nfft")
    if m < a.size:
        raise ValueError("nfft must be at least order + 1")
    spectrum = np.fft.fft(a, m)
    den = spectrum.real**2 + spectrum.imag**2
    if np.any(den == 0):
        raise ValueError("the filter must not vanish on a frequency bin")
    fm, kr = _rate_split(sample_rate)
    with np.errstate(over="ignore"):  # a density past the largest double is +inf (ADR 0900)
        two = np.ldexp(e / (fm * den), -kr)
    g = _Segments(np.zeros(m), m, m, 1, np.ones(m), 1.0, bool(one_sided), "none", m)
    return SpectralDensity(
        frequencies=g.frequencies(sample_rate),
        psd=np.asarray(g.fold(two), dtype=np.float64),
        sample_rate=float(sample_rate),
        nperseg=m,
        num_segments=1,
        one_sided=bool(one_sided),
        bin_width=sample_rate / m,
        enbw_hz=sample_rate / m,
        nfft=m,
    )


def _parts_ldexp(a: NDArray[Any], e: int) -> NDArray[Any]:
    """``a`` times 2^e, real and imaginary parts separately, inf past the doubles."""
    if e == 0:
        return a
    with np.errstate(over="ignore"):
        if not np.iscomplexobj(a):
            return np.asarray(np.ldexp(a, e))
        out = np.empty(a.shape, dtype=np.complex128)
        out.real = np.ldexp(a.real, e)
        out.imag = np.ldexp(a.imag, e)
    return out


def harmonic_f_test(
    samples: ArrayLike,
    sample_rate: float,
    half_bandwidth: float,
    *,
    num_tapers: int | None = None,
    nfft: int | None = None,
) -> HarmonicFTest:
    """Thomson's F-test for a line ``mu*exp(2j*pi*f*n/fs)`` at each bin, by regressing the
    tapered DFTs on the tapers' DC values (conventions: Spectra, Harmonic F-test; ADR 0080)."""
    x = _vector(samples, "samples")
    if not real(sample_rate, "sample_rate") > 0:
        raise ValueError("sample_rate must be positive and finite")
    n = x.size
    if n < 1:
        raise ValueError("samples needs at least 1")
    m = n if nfft is None else count(nfft, "nfft")
    if m < n:
        raise ValueError("nfft must be at least the input length")
    nw, k = _taper_args(n, half_bandwidth, num_tapers)
    if k < 2:
        raise ValueError("the F-test needs at least 2 tapers")
    # times 2^-e when the largest part is past 2^+-500, so no square overflows or underflows;
    # F and p do not depend on the scale, mu is times 2^e again (ADR 0653)
    e = _largest_exponent(np.concatenate([np.real(x), np.imag(x)]))
    e = e if abs(e) > 500 else 0
    x = _parts_ldexp(x, -e)
    tapers = _dpss(n, nw / n, k)
    xs = np.array([np.fft.fft(v * x, m) for v in tapers])
    u = np.array([math.fsum(v) for v in tapers])
    uu = math.fsum(u * u)
    mu = np.sum(u[:, None] * xs, axis=0) / uu
    resid = np.sum(np.abs(xs - mu[None, :] * u[:, None]) ** 2, axis=0)
    num = (k - 1) * np.abs(mu) ** 2 * uu
    with np.errstate(divide="ignore", invalid="ignore"):
        f = np.where(resid > 0, num / resid, np.where(num > 0, math.inf, 0.0))
    p_val = np.where(np.isinf(f), 0.0, (1 + f / (k - 1)) ** -(k - 1))
    mu = _parts_ldexp(mu, e)
    if np.iscomplexobj(x):
        sel = np.fft.fftshift(np.arange(m))
    else:
        sel = np.arange(m // 2 + 1)
    g = _Segments(x, n, n, 1, tapers[0], 1.0, not np.iscomplexobj(x), "none", m)
    return HarmonicFTest(
        frequencies=g.frequencies(sample_rate),
        amplitudes=np.asarray(mu[sel], dtype=np.complex128),
        f_statistic=np.asarray(f[sel], dtype=np.float64),
        p_values=np.asarray(p_val[sel], dtype=np.float64),
        num_tapers=k,
    )


@dataclass(frozen=True)
class LineRemoval:
    """Lines found by the harmonic F-test and the multitaper PSD left once they are removed
    (conventions: Spectra, Multitaper line removal; ADR 0083)."""

    spectrum: SpectralDensity
    line_frequencies: NDArray[np.float64]
    line_amplitudes: NDArray[np.complex128]
    residual: NDArray[np.float64] | NDArray[np.complex128]


def multitaper_line_removal(
    samples: ArrayLike,
    sample_rate: float,
    half_bandwidth: float,
    *,
    probability: float | None = None,
    num_tapers: int | None = None,
    one_sided: bool | None = None,
    nfft: int | None = None,
    adaptive: bool = False,
) -> LineRemoval:
    """Thomson's line removal: subtract the lines the harmonic F-test finds, then the multitaper
    PSD of what remains (conventions: Spectra, Multitaper line removal; ADR 0083)."""
    adaptive = flag(adaptive, "adaptive")
    x = _vector(samples, "samples")
    test = harmonic_f_test(x, sample_rate, half_bandwidth, num_tapers=num_tapers, nfft=nfft)
    n = x.size
    alpha = 1 / n if probability is None else real(probability, "probability")
    if not 0 < alpha <= 1:
        raise ValueError("probability must be in (0, 1]")
    m = n if nfft is None else int(nfft)
    nw, _ = _taper_args(n, half_bandwidth, num_tapers)
    r = math.floor(nw * m / n)
    is_complex = np.iscomplexobj(x)

    def pos(b: int) -> int:
        b %= m
        if is_complex:
            return (b + m // 2) % m
        return b if b <= m // 2 else m - b

    f, p = test.f_statistic, test.p_values
    lines = []
    for j in range(f.size):
        if not p[j] < alpha:
            continue
        b = (j - m // 2) % m if is_complex else j
        window = (pos(b + d) for d in range(-r, r + 1) if d)
        if all(f[j] > f[i] if i < j else f[j] >= f[i] for i in window if i != j):
            lines.append(j)
    t = np.arange(n)
    residual = x.copy()
    for j in lines:
        b = (j - m // 2) % m if is_complex else j
        e = np.exp(2j * np.pi * ((b * t) % m) / m)
        mu = test.amplitudes[j]
        if is_complex:
            residual -= mu * e
        elif b == 0 or 2 * b == m:
            residual -= mu.real * e.real
        else:
            residual -= 2 * (mu * e).real
    spectrum = multitaper_psd(
        residual,
        sample_rate,
        half_bandwidth,
        num_tapers=num_tapers,
        one_sided=one_sided,
        nfft=nfft,
        adaptive=adaptive,
    )
    return LineRemoval(
        spectrum=spectrum,
        line_frequencies=np.asarray(test.frequencies[lines], dtype=np.float64),
        line_amplitudes=np.asarray(test.amplitudes[lines], dtype=np.complex128),
        residual=residual,
    )


def _adaptive(
    eigen: NDArray[np.float64], lam: NDArray[np.float64], noise: float
) -> NDArray[np.float64]:
    """Thomson's adaptive combination, each bin iterated on its own (ADR 0079)."""
    s: NDArray[np.float64] = np.array(eigen[0] if len(lam) == 1 else (eigen[0] + eigen[1]) / 2)
    if noise == 0 or len(lam) == 1:
        return s
    live = s > 0
    for _ in range(1000):
        if not live.any():
            break
        cur = s[live]
        w = lam[:, None] / (lam[:, None] * cur + (1 - lam[:, None]) * noise) ** 2
        new = np.sum(w * eigen[:, live], axis=0) / np.sum(w, axis=0)
        s[live] = new
        done = np.abs(new - cur) <= 1e-10 * new
        idx = np.flatnonzero(live)
        live[idx[done]] = False
    return s


def spectrogram(
    samples: ArrayLike,
    sample_rate: float,
    nperseg: int,
    *,
    noverlap: int | None = None,
    window: str = "hann",
    one_sided: bool | None = None,
    beta: float | None = None,
    detrend: str = "none",
    nfft: int | None = None,
) -> Spectrogram:
    """Welch's segments kept, not averaged: row ``s`` is the PSD of segment ``s`` alone."""
    if nperseg is None:
        raise ValueError("nperseg is required")
    x, e = _past_200_scaled(samples)
    g = _segments(x, sample_rate, nperseg, noverlap, window, one_sided, beta, detrend, nfft)
    with np.errstate(over="ignore"):  # a density past the doubles is +inf (ADR 0683)
        rows = [g.fold(g.power(s) * g.scale) for s in range(g.count)]
        # a time past the doubles is +inf (ADR 0899)
        times = (np.arange(g.count, dtype=np.float64) * g.step + g.n / 2) / sample_rate
    return Spectrogram(
        frequencies=g.frequencies(sample_rate),
        times=times,
        psd=_power_rescaled(np.asarray(rows, dtype=np.float64), e, g.scale_exp),
        sample_rate=float(sample_rate),
        nperseg=g.n,
        num_segments=g.count,
        one_sided=g.one_sided,
        bin_width=sample_rate / g.nfft,
        enbw_hz=_enbw_hz(g.w, sample_rate, g.n),
        nfft=g.nfft,
    )


def wigner_ville(samples: ArrayLike, nfft: int | None = None) -> NDArray[np.float64]:
    """The discrete Wigner-Ville distribution, one row per sample and ``nfft`` (default ``N``)
    columns (conventions: Wigner-Ville distribution; ADR 0919):
    ``W[n, k] = sum_{|m| <= L} x[n+m] conj(x[n-m]) exp(-j 2 pi k m / M)`` with
    ``L = min(n, N-1-n, (M-1)//2)``, real; bin ``k`` is at ``k/(2M)`` cycles per sample. Pass the
    analytic signal of real data to keep its negative frequencies out."""
    z = _wigner_samples(samples)
    return _wigner(z, _wigner_bins(nfft, z.size), None)


def pseudo_wigner_ville(
    samples: ArrayLike, lag_window: ArrayLike, nfft: int | None = None
) -> NDArray[np.float64]:
    """The pseudo Wigner-Ville distribution (conventions: Pseudo Wigner-Ville distribution;
    ADR 0920): :func:`wigner_ville` with each lag ``m`` weighted by ``h[P + m]``, ``h`` the
    ``lag_window`` of odd length ``2P + 1``, used as given, and the lag also limited to ``P``;
    ``W[n, k] = Re sum h[P+m] x[n+m] conj(x[n-m]) exp(-j 2 pi k m / M)``."""
    z = _wigner_samples(samples)
    h = _wigner_window(lag_window, "lag_window")
    return _wigner(z, _wigner_bins(nfft, z.size), h)


def smoothed_pseudo_wigner_ville(
    samples: ArrayLike, lag_window: ArrayLike, time_window: ArrayLike, nfft: int | None = None
) -> NDArray[np.float64]:
    """The smoothed pseudo Wigner-Ville distribution (conventions: Smoothed pseudo Wigner-Ville
    distribution; ADR 0921): :func:`pseudo_wigner_ville` with each lag's products also smoothed
    along time by ``g``, the ``time_window`` of odd length ``2Q + 1``, used as given, the terms
    past either end left out; ``W[n, k] = Re sum_m h[P+m] sum_p g[Q+p] x[n+p+m] conj(x[n+p-m])
    exp(-j 2 pi k m / M)``."""
    z = _wigner_samples(samples)
    h = _wigner_window(lag_window, "lag_window")
    g = _wigner_window(time_window, "time_window")
    return _wigner(z, _wigner_bins(nfft, z.size), h, g)


def _wigner_window(window: ArrayLike, name: str) -> NDArray[np.float64]:
    w = _vector(window, name)
    if w.size % 2 == 0:
        raise ValueError(f"{name} must have an odd length")
    if np.iscomplexobj(w) or not np.all(np.isfinite(w)):
        raise ValueError(f"{name} must be real and finite")
    return np.asarray(w, dtype=np.float64)


def _wigner_samples(samples: ArrayLike) -> NDArray[np.complex128]:
    x = _vector(samples, "samples")
    if x.size == 0:
        raise ValueError("samples must not be empty")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    return np.asarray(x, dtype=np.complex128)


def _wigner_bins(nfft: int | None, size: int) -> int:
    m = size if nfft is None else count(nfft, "nfft")
    if m < 1:
        raise ValueError("nfft must be at least 1")
    return m


def _wigner(
    z: NDArray[np.complex128],
    m: int,
    h: NDArray[np.float64] | None,
    g: NDArray[np.float64] | None = None,
) -> NDArray[np.float64]:
    """Rows ``Re FFT_M`` of ``h[P+m] z[n+m] conj(z[n-m])``, the lag limited by both ends, by ``P``
    and by ``(M-1)//2``, then smoothed along the rows by ``g``; no window when one is None."""
    p = z.size if h is None else (h.size - 1) // 2
    r = np.zeros((z.size, m), dtype=np.complex128)
    for n in range(z.size):
        lim = min(n, z.size - 1 - n, p, (m - 1) // 2)
        t = np.arange(-lim, lim + 1)
        r[n, t % m] = z[n + t] * np.conj(z[n - t])
        if h is not None:
            r[n, t % m] *= h[p + t]
    if g is not None:
        q = (g.size - 1) // 2
        s = np.zeros_like(r)
        for i in range(max(-q, 1 - z.size), min(q, z.size - 1) + 1):
            lo, hi = max(0, -i), min(z.size, z.size - i)
            s[lo:hi] += g[q + i] * r[lo + i : hi + i]
        r = s
    return _dft(r).real


def stft(
    samples: ArrayLike,
    sample_rate: float,
    nperseg: int,
    *,
    noverlap: int | None = None,
    window: str = "hann",
    beta: float | None = None,
    nfft: int | None = None,
) -> Stft:
    """The unscaled DFT of each windowed segment, every bin (ADR 0684)."""
    if nperseg is None:
        raise ValueError("nperseg is required")
    g = _segments(samples, sample_rate, nperseg, noverlap, window, False, beta, "none", nfft)
    with np.errstate(over="ignore"):  # a center past the doubles is +inf (ADR 0901)
        times = (np.arange(g.count, dtype=np.float64) * g.step + g.n / 2) / sample_rate
    rows = np.empty((g.count, g.nfft), dtype=np.complex128)
    for s in range(g.count):
        rows[s] = g.spectrum(s)
    return Stft(
        frequencies=fft_frequencies(g.nfft, sample_rate),
        times=times,
        values=rows,
        sample_rate=float(sample_rate),
        nperseg=g.n,
        noverlap=g.n - g.step,
        nfft=g.nfft,
        num_segments=g.count,
    )


def istft(
    values: ArrayLike,
    nperseg: int,
    *,
    noverlap: int | None = None,
    window: str = "hann",
    beta: float | None = None,
) -> NDArray[np.complex128]:
    """The least-squares signal whose STFT is nearest ``values``, by weighted overlap-add
    (Griffin and Lim, 1984; ADR 0684)."""
    v = np.asarray(values)
    if v.ndim != 2:
        raise ValueError("values must be two-dimensional: one row per segment")
    if v.size and v.dtype.kind not in "iufc":
        raise ValueError("values must be numbers")
    n = count(nperseg, "nperseg")
    if n < 1:
        raise ValueError("nperseg must be at least 1")
    overlap = n // 2 if noverlap is None else count(noverlap, "noverlap")
    if not overlap < n:
        raise ValueError("noverlap must satisfy 0 <= noverlap < nperseg")
    segments, m = v.shape
    if segments < 1:
        raise ValueError("values needs at least one row")
    if m < n:
        raise ValueError("each row needs at least nperseg bins")
    w = _window_for_psd(window, n, beta)
    step = n - overlap
    y = np.fft.ifft(np.asarray(v, dtype=np.complex128), axis=1)[:, :n]
    length = (segments - 1) * step + n
    # sum w*y / sum w^2 as sum u*y / sum u*w, u = w / 2^(e+1) with 2^e <= the sample's largest
    # weight, so a tiny window edge's square does not underflow
    top = np.zeros(length)
    for s in range(segments):
        top[s * step : s * step + n] = np.maximum(top[s * step : s * step + n], np.abs(w))
    _, e = np.frexp(top)
    num = np.zeros(length, dtype=np.complex128)
    den = np.zeros(length)
    for s in range(segments):
        u = np.ldexp(w, -e[s * step : s * step + n])
        num[s * step : s * step + n] += u * y[s]
        den[s * step : s * step + n] += u * w
    out = np.zeros(length, dtype=np.complex128)
    np.divide(num, den, out=out, where=den > 0)
    return out


def _finite_reals(x: ArrayLike, what: str) -> NDArray[np.float64]:
    a = np.asarray(x)
    if a.ndim != 1 or (a.size and a.dtype.kind not in "iuf"):
        raise ValueError(f"{what} must be a 1-D array of real numbers")
    f = a.astype(np.float64)
    if not np.all(np.isfinite(f)):
        raise ValueError(f"{what} must be finite")
    return f


def _largest_exponent(a: NDArray[np.float64]) -> int:
    """The ``e`` with ``2**e <= max|a| < 2**(e + 1)``, 0 when ``a`` is all 0: Lomb-Scargle
    divides its values by ``2**e``, exactly, so no square overflows (ADR 0650)."""
    top = float(np.max(np.abs(a))) if a.size else 0.0
    return math.frexp(top)[1] - 1 if 0 < top < math.inf else 0


def _power_rescaled(out: NDArray[np.float64], e: int, shift: int = 0) -> NDArray[np.float64]:
    """``out`` times ``2**(2e + shift)``, exactly, ``inf`` past the doubles: the power
    normalization of values that were divided by ``2**e`` (ADR 0650), and a scale's split-off
    power of 2 (ADR 0899)."""
    with np.errstate(over="ignore"):
        back: NDArray[np.float64] = np.ldexp(out, 2 * e + shift)
    return back


def lomb_scargle(
    times: ArrayLike,
    values: ArrayLike,
    frequencies: ArrayLike,
    *,
    center: bool = True,
    normalization: str = "standard",
) -> NDArray[np.float64]:
    """Lomb-Scargle periodogram of real ``values`` taken at ``times``, one value per frequency
    (Hz): Scargle's ``P``, or ``2P/sum(y^2)`` for ``"standard"`` (conventions: Spectra)."""
    center = flag(center, "center")
    t = _finite_reals(times, "times")
    y = _finite_reals(values, "values")
    f = _finite_reals(frequencies, "frequencies")
    if t.size != y.size or t.size < 2:
        raise ValueError("times and values must have the same length, at least 2")
    if np.any(f <= 0):
        raise ValueError("frequencies must be positive")
    if normalization not in ("standard", "power"):
        raise ValueError('normalization must be "standard" or "power"')
    e = _largest_exponent(y)
    y = np.ldexp(y, -e)
    if center:
        y = y - np.mean(y)
    out = np.empty(f.size)
    small = 1e-12 * t.size
    for i, fi in enumerate(f):
        w = 2 * math.pi * float(fi)
        s2, c2 = float(np.sum(np.sin(2 * w * t))), float(np.sum(np.cos(2 * w * t)))
        tau = math.atan2(s2, c2) / (2 * w)
        c, s = np.cos(w * (t - tau)), np.sin(w * (t - tau))
        cc, ss = float(np.dot(c, c)), float(np.dot(s, s))
        p = 0.0
        if cc >= small:
            p += float(np.dot(y, c)) ** 2 / cc
        if ss >= small:
            p += float(np.dot(y, s)) ** 2 / ss
        out[i] = p / 2
    if normalization == "standard":
        total = float(np.dot(y, y))
        if not total > 0:
            raise ValueError("the standard normalization needs values that are not all equal")
        out = out * 2 / total
    else:
        out = _power_rescaled(out, e)
    return out


def generalized_lomb_scargle(
    times: ArrayLike,
    values: ArrayLike,
    frequencies: ArrayLike,
    *,
    uncertainties: ArrayLike | None = None,
    normalization: str = "standard",
) -> NDArray[np.float64]:
    """Zechmeister-Kuerster generalized Lomb-Scargle periodogram: the weighted fit of
    ``a cos + b sin + c`` at each frequency (Hz), as the fraction ``(chi2_0 - chi2)/chi2_0`` or for
    ``"power"`` half the drop in chi2 (conventions: Spectra, Generalized Lomb-Scargle; ADR 0081)."""
    t = _finite_reals(times, "times")
    y = _finite_reals(values, "values")
    f = _finite_reals(frequencies, "frequencies")
    if t.size != y.size or t.size < 2:
        raise ValueError("times and values must have the same length, at least 2")
    if uncertainties is None:
        inv = np.ones(t.size)
    else:
        sigma = _finite_reals(uncertainties, "uncertainties")
        if sigma.size != t.size or np.any(sigma <= 0):
            raise ValueError("uncertainties must be positive, one per sample")
        inv = 1 / sigma**2
    if np.any(f <= 0):
        raise ValueError("frequencies must be positive")
    if normalization not in ("standard", "power"):
        raise ValueError('normalization must be "standard" or "power"')
    big_w = float(np.sum(inv))
    w = inv / big_w
    e = _largest_exponent(y)
    y = np.ldexp(y, -e)
    mean = float(np.dot(w, y))
    yy = float(np.dot(w, y * y)) - mean * mean
    equal = bool(np.all(y == y[0]))  # the constant fits them exactly (ADR 1012)
    if normalization == "standard" and (equal or not yy > 0):
        raise ValueError("the standard normalization needs values that are not all equal")
    if equal:
        return np.zeros(f.size)

    def cov(a: NDArray[np.float64], b: NDArray[np.float64]) -> float:
        return float(np.dot(w, a * b)) - float(np.dot(w, a)) * float(np.dot(w, b))

    out = np.empty(f.size)
    for i, fi in enumerate(f):
        om = 2 * math.pi * float(fi)
        c0, s0 = np.cos(om * t), np.sin(om * t)
        tau = math.atan2(2 * cov(c0, s0), cov(c0, c0) - cov(s0, s0)) / (2 * om)
        c, s = np.cos(om * (t - tau)), np.sin(om * (t - tau))
        cc, ss = cov(c, c), cov(s, s)
        p = 0.0
        if cc >= 1e-12:
            p += cov(y, c) ** 2 / cc
        if ss >= 1e-12:
            p += cov(y, s) ** 2 / ss
        out[i] = p / yy if normalization == "standard" else big_w * p / 2
    return out if normalization == "standard" else _power_rescaled(out, e)


def lomb_scargle_multiterm(
    times: ArrayLike,
    values: ArrayLike,
    frequencies: ArrayLike,
    terms: int,
    *,
    uncertainties: ArrayLike | None = None,
    normalization: str = "standard",
) -> NDArray[np.float64]:
    """The weighted fit of a constant and ``terms`` harmonics at each frequency (Hz), as the
    fraction ``(chi2_0 - chi2)/chi2_0`` or for ``"power"`` half the drop in chi2 (conventions:
    Spectra, Multiterm Lomb-Scargle; ADR 0103)."""
    t = _finite_reals(times, "times")
    y = _finite_reals(values, "values")
    f = _finite_reals(frequencies, "frequencies")
    if t.size != y.size or t.size < 2:
        raise ValueError("times and values must have the same length, at least 2")
    k_max = count(terms, "terms")
    if k_max < 1:
        raise ValueError("terms must be at least 1")
    if uncertainties is None:
        inv = np.ones(t.size)
    else:
        sigma = _finite_reals(uncertainties, "uncertainties")
        if sigma.size != t.size or np.any(sigma <= 0):
            raise ValueError("uncertainties must be positive, one per sample")
        inv = 1 / sigma**2
    if np.any(f <= 0):
        raise ValueError("frequencies must be positive")
    if normalization not in ("standard", "power"):
        raise ValueError('normalization must be "standard" or "power"')
    big_w = float(np.sum(inv))
    w = inv / big_w
    e = _largest_exponent(y)
    y = np.ldexp(y, -e)
    yc = y - float(np.dot(w, y))
    yy = float(np.dot(w, yc * yc))
    # the weights need not sum to exactly 1, so equal values can leave a tiny yy
    if normalization == "standard" and (np.all(y == y[0]) or not yy > 0):
        raise ValueError("the standard normalization needs values that are not all equal")
    if np.all(y == y[0]):  # the constant fits them exactly (ADR 1012)
        return np.zeros(f.size)
    out = np.empty(f.size)
    for i, fi in enumerate(f):
        om = 2 * math.pi * float(fi)
        kept: list[tuple[NDArray[np.float64], float]] = []
        explained = 0.0
        for k in range(1, k_max + 1):
            arg = om * k * t
            for column in (np.cos(arg), np.sin(arg)):
                q = column - float(np.dot(w, column))
                for b, bb in kept:
                    q = q - (float(np.dot(w, q * b)) / bb) * b
                qq = float(np.dot(w, q * q))
                if qq < 1e-12:
                    continue
                kept.append((q, qq))
                explained += float(np.dot(w, yc * q)) ** 2 / qq
        out[i] = explained / yy if normalization == "standard" else big_w * explained / 2
    return out if normalization == "standard" else _power_rescaled(out, e)


def lomb_scargle_false_alarm(
    power: float, num_samples: int, *, num_frequencies: int = 1, center: bool = True
) -> float:
    """Chance that white Gaussian noise gives a standard Lomb-Scargle value above ``power`` at any
    of ``num_frequencies`` independent frequencies (conventions: Spectra; ADR 0062)."""
    center = flag(center, "center")
    z = real(power, "power")
    n = count(num_samples, "num_samples")
    m = count(num_frequencies, "num_frequencies")
    d = 3 if center else 2
    if not 0 <= z <= 1:
        raise ValueError("power must be between 0 and 1 (the standard normalization)")
    if n < d + 1:
        raise ValueError(f"num_samples must be at least {d + 1}")
    if m < 1:
        raise ValueError("num_frequencies must be at least 1")
    p1 = (1 - z) ** ((n - d) / 2)
    return 1.0 if p1 == 1 else -math.expm1(m * math.log1p(-p1))


def lomb_scargle_false_alarm_level(
    probability: float, num_samples: int, *, num_frequencies: int = 1, center: bool = True
) -> float:
    """The standard Lomb-Scargle value that white Gaussian noise exceeds with chance
    ``probability`` over ``num_frequencies`` independent frequencies: the inverse of
    ``lomb_scargle_false_alarm`` (conventions: Spectra; ADR 0082)."""
    center = flag(center, "center")
    p = real(probability, "probability")
    n = count(num_samples, "num_samples")
    m = count(num_frequencies, "num_frequencies")
    d = 3 if center else 2
    if not 0 <= p <= 1:
        raise ValueError("probability must be between 0 and 1")
    if n < d + 1:
        raise ValueError(f"num_samples must be at least {d + 1}")
    if m < 1:
        raise ValueError("num_frequencies must be at least 1")
    if p == 0:
        return 1.0
    p1 = -math.expm1(math.log1p(-p) / m) if p < 1 else 1.0
    if p1 < 2.0**-1022:  # P1 rounded to 0 or a subnormal: it is p/M to within p (ADR 0893)
        return -math.expm1(2 * (math.log(p) - math.log(m)) / (n - d))
    return -math.expm1(2 * math.log(p1) / (n - d))


def lomb_scargle_false_alarm_baluev(
    power: float, times: ArrayLike, max_frequency: float, *, center: bool = True
) -> float:
    """Baluev's alias-free estimate of the chance that white Gaussian noise gives a standard
    Lomb-Scargle value above ``power`` anywhere up to ``max_frequency`` for these sample times
    (conventions: Spectra; ADR 0098)."""
    center = flag(center, "center")
    z = real(power, "power")
    if not 0 <= z <= 1:
        raise ValueError("power must be between 0 and 1 (the standard normalization)")
    return _baluev(z, *_baluev_setup(times, max_frequency, center))


def lomb_scargle_bootstrap(
    times: ArrayLike,
    values: ArrayLike,
    frequencies: ArrayLike,
    draws: int,
    *,
    seed: int | np.random.Generator,
    center: bool = True,
) -> NDArray[np.float64]:
    """The highest standard Lomb-Scargle value over ``frequencies`` for each of ``draws``
    resamplings of ``values`` with replacement at the same ``times``, in draw order
    (conventions: Spectra; ADR 0101)."""
    center = flag(center, "center")
    lomb_scargle(times, values, frequencies, center=center)  # checks everything else
    t = np.asarray(times, dtype=np.float64)
    y = np.asarray(values, dtype=np.float64)
    f = reals(frequencies, "frequencies")
    if f.size == 0:
        raise ValueError("frequencies must not be empty")
    k = count(draws, "draws")
    if k < 1:
        raise ValueError("draws must be at least 1")
    rng = (
        seed
        if isinstance(seed, np.random.Generator)
        else np.random.default_rng(count(seed, "seed"))
    )
    n = y.size
    peaks = np.zeros(k)
    for i in range(k):
        drawn = y[rng.integers(0, n, size=n)]
        if np.all(drawn == drawn[0]) if center else not np.any(drawn):
            continue  # nothing to normalize: the peak is 0
        peaks[i] = float(np.max(lomb_scargle(t, drawn, f, center=center)))
    return peaks


def lomb_scargle_false_alarm_level_baluev(
    probability: float, times: ArrayLike, max_frequency: float, *, center: bool = True
) -> float:
    """The standard Lomb-Scargle value that white Gaussian noise exceeds with chance
    ``probability`` anywhere up to ``max_frequency``: the inverse of
    :func:`lomb_scargle_false_alarm_baluev`, by bisection (conventions: Spectra; ADR 0099)."""
    center = flag(center, "center")
    p = real(probability, "probability")
    if not 0 <= p <= 1:
        raise ValueError("probability must be between 0 and 1")
    setup = _baluev_setup(times, max_frequency, center)
    if p == 1:
        return 0.0  # F(0) = 1 is not above 1
    lo, hi = 0.0, 1.0
    while True:
        m = lo + (hi - lo) / 2
        if m in (lo, hi):
            return hi
        if _baluev(m, *setup) > p:
            lo = m
        else:
            hi = m


def _baluev_setup(times: ArrayLike, max_frequency: float, center: bool) -> tuple[int, int, float]:
    """Checks the times and ``f_max``; returns ``N_K``, ``N_H`` and ``f_max·√(4πD)`` times gamma."""
    t = _finite_reals(times, "times")
    fmax = real(max_frequency, "max_frequency")
    d, h = (3, 1) if center else (2, 0)
    n = t.size
    if n < d + 1:
        raise ValueError(f"times must have at least {d + 1} values")
    if not float(np.max(t) - np.min(t)) > 0:
        raise ValueError("times must not all be equal")
    if fmax <= 0:
        raise ValueError("max_frequency must be positive")
    nk, nh = n - d, n - h
    mean = float(np.mean(t))
    var = float(np.mean((t - mean) ** 2))
    k, r = (2, 1 / math.sqrt(math.pi)) if nh % 2 == 0 else (3, math.sqrt(math.pi) / 2)
    while k < nh:
        r = r * k / (k - 1)
        k += 2
    gamma = math.sqrt(2 / nh) * r
    return nk, nh, fmax * math.sqrt(4 * math.pi * var) * gamma


def _baluev(z: float, nk: int, nh: int, scale: float) -> float:
    """The Baluev value at ``z`` for the numbers from :func:`_baluev_setup`."""
    p1 = (1 - z) ** (nk / 2)
    if p1 == 1:
        return 1.0
    tau = scale * (1 - z) ** ((nk - 1) / 2)
    tau *= math.sqrt(nh * z / 2)
    return -math.expm1(math.log1p(-p1) - tau)


def lomb_scargle_frequencies(
    times: ArrayLike, *, oversampling: float = 5.0, max_frequency: float | None = None
) -> NDArray[np.float64]:
    """Frequency grid ``k / (oversampling * T)``, ``k = 1, 2, ...`` up to ``max_frequency``
    (default ``N / (2T)``), for :func:`lomb_scargle` (conventions: Spectra; ADR 0062)."""
    t = _finite_reals(times, "times")
    if t.size < 2:
        raise ValueError("times must have at least 2 values")
    lo, hi = float(np.min(t)), float(np.max(t))
    if not hi > lo:
        raise ValueError("times must not all be equal")
    os_ = real(oversampling, "oversampling")
    # times times 2^-s, so that T, 2T and oversampling*T cannot overflow; frequencies 2^s (ADR 0652)
    et = _largest_exponent(t)
    s = max(0, et - 1019, et + math.frexp(os_)[1] - 1015) if os_ > 0 else 0
    span = math.ldexp(hi, -s) - math.ldexp(lo, -s)
    if max_frequency is None:
        fmax = t.size / (2 * span)
    else:
        with np.errstate(over="ignore"):
            fmax = float(np.ldexp(real(max_frequency, "max_frequency"), s))
    if os_ <= 0 or fmax <= 0:
        raise ValueError("oversampling and max_frequency must be positive")
    df = 1 / (os_ * span)
    # oversampling * span overflowing rounds df to 0: an unbounded grid, as in IEEE division
    ratio = fmax / df + 1e-9 if df > 0 else math.inf
    if not ratio < 10**7 + 1:  # also catches an infinite ratio
        raise ValueError("the grid would have more than 10^7 frequencies")
    k = math.floor(ratio)
    return np.ldexp(np.arange(1, k + 1, dtype=np.float64) * df, -s)


def _median_bias(k: int) -> float:
    """The expected median of ``k`` independent unit-mean exponential values (conventions: PSD)."""
    m = k // 2
    b = math.fsum(1.0 / i for i in range(m + 1, k + 1))
    return b + 1.0 / k if k % 2 == 0 else b


def _window_for_psd(name: str, n: int, beta: float | None) -> NDArray[np.float64]:
    w = window(name, n, beta=beta)
    if not np.any(w):
        raise ValueError(f"{name} window of length {n} is all zeros")
    return w


Span = tuple[float, float]


def _bins(
    frequencies: ArrayLike, psd: ArrayLike, span: Span | ArrayLike | None
) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64]]:
    """Validated bin powers ``psd*delta`` and bin edges ``left``, ``right``, clipped to span."""
    power, left, right, s = _scaled_bins(frequencies, psd, span)
    with np.errstate(under="ignore"):
        return np.ldexp(power, s), left, right


def _scaled_bins(
    frequencies: ArrayLike, psd: ArrayLike, span: Span | ArrayLike | None
) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64], int]:
    """As ``_bins``, with the powers over ``2**s``, ``s <= 0``: the spacing times ``2**-s``,
    exactly, as far as leaves the largest power below ``2**960`` and the spacing below
    ``2**1000``, so tiny bins on a tiny PSD do not underflow. ``power * 2**s`` is ``psd*delta``
    to the bit wherever that is normal, and a density is ``power`` over the width times
    ``2**-s``; ``s`` is 0 when the largest power is already past ``2**959`` (ADR 0813)."""
    f = reals(frequencies, "frequencies")
    p = reals(psd, "psd")
    if f.ndim != 1 or p.shape != f.shape:
        raise ValueError("frequencies and psd must be 1-D arrays of the same length")
    if f.size < 2:
        raise ValueError("need at least two bins")
    if not np.all(np.isfinite(f)):
        raise ValueError("frequencies must be finite")
    if not (np.all(np.isfinite(p)) and np.all(p >= 0)):
        raise ValueError("psd must be finite and non-negative")
    with np.errstate(over="ignore", invalid="ignore"):
        delta = float(f[-1] - f[0]) / (f.size - 1)
        even = np.all(np.abs(np.diff(f) - delta) <= 1e-6 * delta)  # NaN fails
    if not (math.isfinite(delta) and delta > 0 and even):
        raise ValueError("frequencies must be ascending, evenly spaced, with a finite spacing")
    left, right = f - delta / 2, f + delta / 2
    if span is not None:
        s = np.asarray(span, dtype=np.float64)
        if s.shape != (2,) or not (s[0] <= f[0] and s[1] >= f[-1]):
            raise ValueError(
                "span must be (low, high) with low <= the first and high >= the last bin"
            )
        left, right = np.maximum(left, s[0]), np.minimum(right, s[1])
    if not np.all(right > left):
        raise ValueError("half a bin rounds to nothing at these frequencies")
    ed = math.frexp(delta)[1]
    up = max(_largest_exponent(p) + 1 + ed - 960, ed - 1000) if np.any(p > 0) else 0
    scale = min(0, up)
    power = p * math.ldexp(delta, -scale)
    with np.errstate(over="ignore"):
        total = float(np.ldexp(np.sum(power), scale))
    if not math.isfinite(total):
        raise ValueError("psd too large: the bin powers or their sum overflow")
    return power, left, right, scale


@dataclass(frozen=True)
class OccupiedBandwidth:
    """Occupied bandwidth by the β/2 method; frequencies in the PSD's axis."""

    bandwidth: float
    lower: float
    upper: float
    total_power: float
    fraction: float


def occupied_bandwidth(
    frequencies: ArrayLike,
    psd: ArrayLike,
    fraction: float = 0.99,
    *,
    span: Span | ArrayLike | None = None,
) -> OccupiedBandwidth:
    """Band holding ``fraction`` of the power, with ``(1-fraction)/2`` left out on each side.

    ``span`` clips the outer bins (a one-sided PSD: ``SpectralDensity.span``, ``(0, fs/2)``).
    """
    if not 0 < fraction <= 1:
        raise ValueError("fraction must be in (0, 1]")
    # the powers over 2^s, scaled back only for the total (ADR 0813)
    power, left, right, s = _scaled_bins(frequencies, psd, span)
    cum = np.concatenate(([0.0], np.cumsum(power)))  # cum[k] = power before bin k
    total = float(cum[-1])
    if not total > 0:
        raise ValueError("total power must be positive")
    lo_target = (1 - fraction) / 2 * total
    hi_target = (1 + fraction) / 2 * total
    k_lo = int(np.argmax(cum[1:] > lo_target))
    lower = float(left[k_lo] + (lo_target - cum[k_lo]) / power[k_lo] * (right[k_lo] - left[k_lo]))
    k_hi = int(np.nonzero(cum[:-1] < hi_target)[0][-1])
    upper = float(left[k_hi] + (hi_target - cum[k_hi]) / power[k_hi] * (right[k_hi] - left[k_hi]))
    with np.errstate(under="ignore"):
        total = math.ldexp(total, s)
    return OccupiedBandwidth(
        bandwidth=upper - lower, lower=lower, upper=upper, total_power=total, fraction=fraction
    )


@dataclass(frozen=True)
class Acpr:
    """Adjacent channel power ratio: power in each adjacent channel relative to the main one
    (conventions: Spectra, ACPR)."""

    main_power: float
    lower_power: NDArray[np.float64]
    upper_power: NDArray[np.float64]
    lower_dbc: NDArray[np.float64]
    upper_dbc: NDArray[np.float64]


def acpr(
    frequencies: ArrayLike,
    psd: ArrayLike,
    center: float,
    bandwidth: float,
    offsets: ArrayLike,
    *,
    adjacent_bandwidth: float | None = None,
    span: Span | ArrayLike | None = None,
) -> Acpr:
    """Power in the main channel and in the lower and upper channels at each center-to-center
    offset, by the channel power rule; every channel must lie inside the spectrum."""
    c = real(center, "center")
    b = real(bandwidth, "bandwidth")
    ba = b if adjacent_bandwidth is None else real(adjacent_bandwidth, "adjacent_bandwidth")
    if not (b > 0 and ba > 0):
        raise ValueError("bandwidth and adjacent_bandwidth must be positive")
    o = reals(offsets, "offsets")
    if o.ndim != 1 or o.size == 0 or not np.all(np.isfinite(o) & (o > 0)):
        raise ValueError("offsets must be a non-empty list of finite values > 0")
    power, left, right, s = _scaled_bins(frequencies, psd, span)  # over 2^s (ADR 0817)
    slack = 1e-9 * float(np.max(right - left))  # rounding in center +- offset +- width/2

    def channel(low: float, high: float) -> tuple[float, int]:
        if low < left[0] - slack or high > right[-1] + slack:
            raise ValueError(
                f"channel [{low}, {high}] leaves the spectrum [{left[0]}, {right[-1]}]"
            )
        overlap = np.clip(np.minimum(right, high) - np.maximum(left, low), 0.0, None)
        return _channel(power, overlap, right - left, s)

    main = channel(c - b / 2, c + b / 2)
    if not main[0] > 0:
        raise ValueError("the main channel has no power")
    lower = [channel(c - v - ba / 2, c - v + ba / 2) for v in o]
    upper = [channel(c + v - ba / 2, c + v + ba / 2) for v in o]
    return _acpr(main, lower, upper)


def _channel(
    power: NDArray[np.float64], weight: NDArray[np.float64], width: NDArray[np.float64], s: int
) -> tuple[float, int]:
    """A channel's power ``sum(power * weight / width)`` of the scaled bins' powers (over ``2**s``)
    as ``(a, e)``, the power ``a * 2**e``: the powers the channel takes over the power of 2 of
    their largest, and the weights and widths over that of the widest bin, all exactly, so no
    product leaves the doubles; ``a * 2**e`` is the old sum to the bit wherever that had no
    subnormal or infinite term (ADR 0817)."""
    taken = np.where(weight > 0, power, 0.0)
    e, ew = _largest_exponent(taken), _largest_exponent(width)
    a = float(np.sum(np.ldexp(taken, -e) * np.ldexp(weight, -ew) / np.ldexp(width, -ew)))
    return a, e + s


def _scaled_back(a: float, e: int) -> float:
    """``a * 2**e``: 0 below the doubles, ``inf`` past them."""
    with np.errstate(over="ignore", under="ignore"):
        return float(np.ldexp(a, e))


def _acpr(
    main: tuple[float, int], lower: list[tuple[float, int]], upper: list[tuple[float, int]]
) -> Acpr:
    """The ACPR from the channels' ``(a, e)``: each dBc value the difference of the logs of the
    scaled-back powers wherever both are normal doubles, as before, else of the ``a`` and their
    exponents, so a channel that underflows keeps its digits (ADR 0817)."""
    tiny = sys.float_info.min
    m = _scaled_back(*main)
    db_main = math.log10(m) if m >= tiny else math.nan

    def side(parts: list[tuple[float, int]]) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
        a = np.array([p[0] for p in parts])
        e = np.array([p[1] - main[1] for p in parts], dtype=float)
        out = np.array([_scaled_back(*p) for p in parts])
        with np.errstate(divide="ignore", invalid="ignore"):
            old = 10 * (np.log10(out) - db_main)
            new = 10 * (np.log10(a) - math.log10(main[0]) + e * math.log10(2))
        normal = (out >= tiny) & (out < math.inf) & (tiny <= m < math.inf)
        return out, np.where(normal, old, new)

    (lo, lo_db), (up, up_db) = side(lower), side(upper)
    return Acpr(m, lo, up, lo_db, up_db)


@dataclass(frozen=True)
class NoisePowerRatio:
    """Loaded and notch power densities and their ratio (conventions: Spectra, Noise power
    ratio; ADR 0118). Densities are in the PSD's units."""

    loaded_density: float
    notch_density: float
    npr_db: float


def noise_power_ratio(
    frequencies: ArrayLike,
    psd: ArrayLike,
    band: ArrayLike,
    notch: ArrayLike,
    *,
    span: Span | ArrayLike | None = None,
) -> NoisePowerRatio:
    """Mean PSD of the loaded ``band`` outside the ``notch`` over the mean PSD in the notch, each
    by the channel power rule; ``band = (low, high)`` and ``notch = (low, high)`` in Hz."""
    b = reals(band, "band")
    n = reals(notch, "notch")
    if b.shape != (2,) or n.shape != (2,):
        raise ValueError("band and notch must each be (low, high)")
    if not (np.all(np.isfinite(b)) and np.all(np.isfinite(n))):
        raise ValueError("band and notch edges must be finite")
    b_lo, b_hi, n_lo, n_hi = float(b[0]), float(b[1]), float(n[0]), float(n[1])
    if not b_lo < n_lo < n_hi < b_hi:
        raise ValueError("need band low < notch low < notch high < band high")
    power, left, right, s = _scaled_bins(frequencies, psd, span)  # over 2^s (ADR 0817)
    slack = 1e-9 * float(np.max(right - left))  # as for acpr
    if b_lo < left[0] - slack or b_hi > right[-1] + slack:
        raise ValueError(f"band [{b_lo}, {b_hi}] leaves the spectrum [{left[0]}, {right[-1]}]")

    def channel(low: float, high: float) -> tuple[float, int]:
        overlap = np.clip(np.minimum(right, high) - np.maximum(left, low), 0.0, None)
        return _channel(power, overlap, right - left, s)

    def density(parts: list[tuple[float, int]], width: float) -> tuple[float, int]:
        # the parts on a common power of 2, and the width over its own, exactly (ADR 0817)
        e = max((p[1] for p in parts if p[0] > 0), default=0)
        total = sum(_scaled_back(a, x - e) for a, x in parts)
        ew = math.frexp(width)[1] - 1
        return total / math.ldexp(width, -ew), e - ew

    loaded = density([channel(b_lo, n_lo), channel(n_hi, b_hi)], (n_lo - b_lo) + (b_hi - n_hi))
    if not loaded[0] > 0:
        raise ValueError("the loaded band has no power")
    inside = density([channel(n_lo, n_hi)], n_hi - n_lo)
    lo, ni = _scaled_back(*loaded), _scaled_back(*inside)
    tiny = sys.float_info.min
    if inside[0] == 0:
        npr = math.inf
    elif tiny <= lo < math.inf and tiny <= ni < math.inf:
        npr = 10 * (math.log10(lo) - math.log10(ni))
    else:  # from the scaled densities, so a density that underflows keeps its digits
        npr = 10 * (
            math.log10(loaded[0]) - math.log10(inside[0]) + (loaded[1] - inside[1]) * math.log10(2)
        )
    return NoisePowerRatio(lo, ni, npr)


@dataclass(frozen=True)
class SpectralFlatness:
    """Geometric and arithmetic mean of the PSD over a band, and their ratio (conventions:
    Spectra, Spectral flatness; ADR 0120). Means are in the PSD's units."""

    geometric_mean: float
    arithmetic_mean: float
    flatness: float
    flatness_db: float


@dataclass(frozen=True)
class SpectralCrest:
    """Peak and mean of the PSD over a band, and their ratio (conventions: Spectra, Spectral
    crest factor; ADR 0125). Peak and mean are in the PSD's units."""

    peak: float
    mean: float
    crest: float
    crest_db: float


@dataclass(frozen=True)
class SpectralShape:
    """Skewness and kurtosis of a PSD over a band (conventions: Spectra, Spectral skewness and
    kurtosis; ADR 0126). The kurtosis is not the excess: a flat band gives 9/5."""

    skewness: float
    kurtosis: float


@dataclass(frozen=True)
class SpectralSlope:
    """The least-squares line through a PSD over a band (conventions: Spectra, Spectral slope;
    ADR 0127): ``level`` at ``center`` Hz, ``slope`` per Hz, in the PSD's units or dB."""

    center: float
    level: float
    slope: float


@dataclass(frozen=True)
class HarmonicCentroid:
    """The amplitude-weighted mean frequency of the harmonic tones and their spread about it,
    both in Hz (conventions: Spectra, Harmonic centroid; ADR 0145)."""

    centroid: float
    spread: float


@dataclass(frozen=True)
class Tristimulus:
    """The share of harmonic amplitude in the fundamental (``first``), orders 2-4 (``second``)
    and orders 5 and up (``third``) (conventions: Spectra, Tristimulus; ADR 0142)."""

    first: float
    second: float
    third: float


@dataclass(frozen=True)
class HarmonicSeries:
    """The fundamental that best explains a list of tones (conventions: Spectra, Harmonic
    series; ADR 0139): its least-squares ``fundamental``, each tone's harmonic ``orders`` (0 when
    unmatched), and how many tones ``matched``."""

    fundamental: float
    orders: NDArray[np.int64]
    matched: int


@dataclass(frozen=True)
class PeakWidth:
    """A peak's width at a level below its top (conventions: Spectra, Peak widths; ADR 0138):
    its bin ``index``, the ``level``, the crossings ``left`` and ``right`` in Hz, and the
    ``width`` between them."""

    index: int
    level: float
    left: float
    right: float
    width: float


@dataclass(frozen=True)
class Tone:
    """A tone found in a PSD (conventions: Spectra, Find tones; ADR 0137): its peak bin
    ``index``, its interpolated ``frequency`` and ``height``, and its peak's ``prominence``."""

    index: int
    frequency: float
    height: float
    prominence: float


@dataclass(frozen=True)
class PeakEstimate:
    """A peak's vertex from a parabola through three bins (conventions: Spectra, Peak
    interpolation; ADR 0136): its ``frequency``, its ``height``, and its ``offset`` in bins."""

    frequency: float
    height: float
    offset: float


@dataclass(frozen=True)
class SpectralPeak:
    """A local maximum of a PSD (conventions: Spectra, Spectral peaks; ADR 0135): its middle
    bin ``index``, the ``frequency`` at its middle, its ``height`` and its ``prominence``."""

    index: int
    frequency: float
    height: float
    prominence: float


@dataclass(frozen=True)
class HarmonicToNoise:
    """The power at a fundamental's harmonics and everywhere else (conventions: Spectra,
    Harmonic-to-noise ratio; ADR 0143): ``harmonic`` and ``noise``, ``ratio = harmonic / noise``
    and ``ratio_db`` in dB."""

    harmonic: float
    noise: float
    ratio: float
    ratio_db: float


@dataclass(frozen=True)
class BandEnergyRatio:
    """The power above and below a split frequency (conventions: Spectra, Band energy ratio;
    ADR 0134): ``low`` and ``high``, ``ratio = high / low`` and ``ratio_db`` in dB."""

    low: float
    high: float
    ratio: float
    ratio_db: float


@dataclass(frozen=True)
class SpectralContrast:
    """The loudest and quietest parts of a band (conventions: Spectra, Spectral contrast; ADR
    0133): the mean densities ``peak`` and ``valley`` over the top and bottom fraction of the
    band's width, and ``contrast_db = 10 log10(peak / valley)``."""

    peak: float
    valley: float
    contrast_db: float


@dataclass(frozen=True)
class SpectralEntropy:
    """Differential entropy of a band's normalized PSD (conventions: Spectra, Spectral entropy;
    ADR 0128): ``entropy`` in nats, ``entropy_bandwidth = exp(entropy)`` in Hz, and that over
    the band's width as ``normalized``."""

    entropy: float
    entropy_bandwidth: float
    normalized: float


def _band_edges(
    band: ArrayLike | None, left: NDArray[np.float64], right: NDArray[np.float64]
) -> tuple[float, float]:
    """The band's edges, checked as for ACPR's channels; the whole spectrum for None."""
    if band is None:
        return float(left[0]), float(right[-1])
    b = reals(band, "band")
    if b.shape != (2,) or not np.all(np.isfinite(b)):
        raise ValueError("band must be (low, high) with finite edges")
    lo, hi = float(b[0]), float(b[1])
    if not lo < hi:
        raise ValueError("band low must be below band high")
    slack = 1e-9 * float(np.max(right - left))  # as for acpr
    if lo < left[0] - slack or hi > right[-1] + slack:
        raise ValueError(f"band [{lo}, {hi}] leaves the spectrum [{left[0]}, {right[-1]}]")
    return lo, hi


@dataclass(frozen=True)
class SpectralMoments:
    """Power, centroid and RMS bandwidth of a PSD over a band (conventions: Spectra, Spectral
    centroid and RMS bandwidth; ADR 0121). Frequencies are in the PSD's axis."""

    power: float
    centroid: float
    rms_bandwidth: float


def spectral_moments(
    frequencies: ArrayLike,
    psd: ArrayLike,
    *,
    band: ArrayLike | None = None,
    span: Span | ArrayLike | None = None,
) -> SpectralMoments:
    """Power, centroid and RMS bandwidth of the PSD taken as constant over each bin, integrated
    exactly over ``band = (low, high)`` in Hz (the whole spectrum by default)."""
    power, left, right, s = _scaled_bins(frequencies, psd, span)  # over 2^s (ADR 0813)
    lo, hi = _band_edges(band, left, right)
    a, b = np.maximum(left, lo), np.minimum(right, hi)
    keep = b > a
    a, b, d = a[keep], b[keep], (power / np.ldexp(right - left, -s))[keep]
    # Edges past 2^+-200 divided by 2^e, exactly, so no cube leaves the doubles; power,
    # centroid and RMS bandwidth are times 2^e (ADR 0658).
    e = _exponent_past_200(np.concatenate([a, b]))
    a, b = np.ldexp(a, -e), np.ldexp(b, -e)
    # A density past 2^+-200 divided by 2^g too, so the power is times 2^(e + g) (ADR 0694).
    g = _exponent_past_200(d)
    d = np.ldexp(d, -g)
    total = float(np.sum(d * (b - a)))
    if not total > 0:
        raise ValueError("the band has no power")
    c = float(np.sum(d * (b - a) * (a + b) / 2)) / total
    var = float(np.sum(d * ((b - c) ** 3 - (a - c) ** 3) / 3)) / total
    with np.errstate(over="ignore", under="ignore"):
        back = np.ldexp([total, c, math.sqrt(max(var, 0.0))], [e + g, e, e])
    return SpectralMoments(float(back[0]), float(back[1]), float(back[2]))


def spectral_shape(
    frequencies: ArrayLike,
    psd: ArrayLike,
    *,
    band: ArrayLike | None = None,
    span: Span | ArrayLike | None = None,
) -> SpectralShape:
    """Skewness and kurtosis of the PSD taken as constant over each bin, integrated exactly about
    the centroid over ``band = (low, high)`` in Hz (the whole spectrum by default)."""
    power, left, right, s = _scaled_bins(frequencies, psd, span)  # over 2^s (ADR 0813)
    lo, hi = _band_edges(band, left, right)
    a, b = np.maximum(left, lo), np.minimum(right, hi)
    keep = b > a
    a, b, d = a[keep], b[keep], (power / np.ldexp(right - left, -s))[keep]
    # The shape does not depend on the scale: edges past 2^+-200 divided by 2^e (ADR 0658),
    # and a density past 2^+-200 by a power of 2 of its own (ADR 0694).
    e = _exponent_past_200(np.concatenate([a, b]))
    a, b = np.ldexp(a, -e), np.ldexp(b, -e)
    d = np.ldexp(d, -_exponent_past_200(d))
    total = float(np.sum(d * (b - a)))
    if not total > 0:
        raise ValueError("the band has no power")
    c = float(np.sum(d * (b - a) * (a + b) / 2)) / total
    m2, m3, m4 = (
        float(np.sum(d * ((b - c) ** (j + 1) - (a - c) ** (j + 1)) / (j + 1))) / total
        for j in (2, 3, 4)
    )
    if not m2 > 0:
        raise ValueError("the band has no spread")
    return SpectralShape(m3 / m2**1.5, m4 / (m2 * m2))


def spectral_slope(
    frequencies: ArrayLike,
    psd: ArrayLike,
    *,
    band: ArrayLike | None = None,
    span: Span | ArrayLike | None = None,
    db: bool = False,
) -> SpectralSlope:
    """The continuous least-squares line through the PSD, taken as constant over each bin (in dB
    with ``db``), over ``band = (low, high)`` in Hz (the whole spectrum by default)."""
    db = flag(db, "db")
    d, left, right = _densities(frequencies, psd, span)  # ADR 0816
    lo, hi = _band_edges(band, left, right)
    a, b = np.maximum(left, lo), np.minimum(right, hi)
    keep = b > a
    a, b, d = a[keep], b[keep], d[keep]
    if not np.any(d > 0):
        raise ValueError("the band has no power")
    if db:
        if np.any(d == 0):
            raise ValueError("with db, every bin in the band must have a positive PSD")
        d = 10 * np.log10(d)
    # The fit from the axis over 2^k, k the exponent of the farther band edge, and the PSD over
    # 2^e, e the exponent of its largest, exactly, so no width cubed or product leaves the
    # doubles; level and slope are scaled back at the end (ADR 0806).
    k = _largest_exponent(np.array([lo, hi]))
    e = _largest_exponent(d)
    lo, hi, a, b, d = (
        math.ldexp(lo, -k),
        math.ldexp(hi, -k),
        np.ldexp(a, -k),
        np.ldexp(b, -k),
        np.ldexp(d, -e),
    )
    center, width = (lo + hi) / 2, hi - lo
    level = float(np.sum(d * (b - a))) / width
    moment = float(np.sum(d * ((b - center) ** 2 - (a - center) ** 2) / 2))
    slope = moment / (width**3 / 12)
    with np.errstate(over="ignore"):
        return SpectralSlope(
            math.ldexp(center, k), float(np.ldexp(level, e)), float(np.ldexp(slope, e - k))
        )


def spectral_decrease(
    frequencies: ArrayLike,
    psd: ArrayLike,
    *,
    band: ArrayLike | None = None,
    span: Span | ArrayLike | None = None,
) -> float:
    """How fast the PSD falls from the band's first bin: each later piece's change in density
    over its distance in bins, weighted by width, over the later pieces' power (conventions:
    Spectra, Spectral decrease; ADR 0130)."""
    d, left, right = _densities(frequencies, psd, span)  # ADR 0816
    lo, hi = _band_edges(band, left, right)
    f = np.asarray(frequencies, dtype=float)
    step = float(f[1] - f[0])
    a, b = np.maximum(left, lo), np.minimum(right, hi)
    keep = b > a
    a, b, d = a[keep], b[keep], d[keep]
    if d.size < 2:
        raise ValueError("the band must hold at least two bins")
    # The decrease depends on neither scale: the axis over 2^k, k the exponent of the farther band
    # edge, and the PSD over 2^e of its largest, exactly, so no product leaves the doubles
    # (ADR 0808).
    k = _largest_exponent(np.array([lo, hi]))
    a, b, step = np.ldexp(a, -k), np.ldexp(b, -k), math.ldexp(step, -k)
    d = np.ldexp(d, -_largest_exponent(d))
    w, m = b - a, (a + b) / 2
    rest = float(np.sum(d[1:] * w[1:]))
    if not rest > 0:
        raise ValueError("the band has no power after its first bin")
    return float(np.sum((d[1:] - d[0]) * w[1:] * step / (m[1:] - m[0]))) / rest


def spectral_peaks(
    frequencies: ArrayLike, psd: ArrayLike, *, min_prominence: float = 0.0
) -> list[SpectralPeak]:
    """The PSD's local maxima with their prominence, in order of frequency; a plateau is one
    peak, and the first and last bins are never peaks."""
    floor = real(min_prominence, "min_prominence")
    if floor < 0:
        raise ValueError("min_prominence must be >= 0")
    _bins(frequencies, psd, None)
    f = np.asarray(frequencies, dtype=float)
    x = [float(v) for v in np.asarray(psd, dtype=float)]
    n = len(x)
    out = []
    i = 1
    while i < n - 1:
        j = i
        while j + 1 < n and x[j + 1] == x[i]:
            j += 1
        h = x[i]
        if x[i - 1] < h and j < n - 1 and x[j + 1] < h:
            prom = h - _peak_base(x, i, j)
            if prom >= floor:
                out.append(SpectralPeak((i + j) // 2, float(f[i] + f[j]) / 2, h, prom))
        i = j + 1
    return out


def _peak_base(x: list[float], i: int, j: int) -> float:
    """The higher of the lowest bins on each side of the peak run ``i..j``, out to a higher bin
    or the edge: the peak's height less its prominence, before rounding."""
    h, n = x[i], len(x)
    lo_left = h
    k = i
    while k >= 0 and x[k] <= h:
        lo_left = min(lo_left, x[k])
        k -= 1
    lo_right = h
    k = j
    while k < n and x[k] <= h:
        lo_right = min(lo_right, x[k])
        k += 1
    return max(lo_left, lo_right)


def interpolate_peak(
    frequencies: ArrayLike, psd: ArrayLike, index: int, *, scale: str = "db"
) -> PeakEstimate:
    """The vertex of the parabola through the peak bin ``index`` and its neighbours, fitted to
    the PSD in dB (``"db"``) or as it is (``"linear"``)."""
    if scale not in ("db", "linear"):
        raise ValueError('scale must be "db" or "linear"')
    _bins(frequencies, psd, None)  # the bins before the index, as C# checks them
    k = count(index, "index")
    f = np.asarray(frequencies, dtype=float)
    x = np.asarray(psd, dtype=float)
    n = f.size
    if not 1 <= k <= n - 2:
        raise ValueError("index must be an interior bin, 1 <= index <= n - 2")
    if x[k] < x[k - 1] or x[k] < x[k + 1]:
        raise ValueError("the bin at index must not be lower than its neighbours")
    if scale == "db" and not min(x[k - 1 : k + 2]) > 0:
        raise ValueError("the three bins must be positive on the dB scale")
    got = _vertex(f, x, k, scale)
    if got is None:
        raise ValueError("the three bins are flat")
    return got


def _vertex(
    f: NDArray[np.float64], x: NDArray[np.float64], k: int, scale: str
) -> PeakEstimate | None:
    """The parabola's vertex through bins ``k - 1, k, k + 1``, or None where it is undefined."""
    a, b, c = float(x[k - 1]), float(x[k]), float(x[k + 1])
    peak = b
    if scale == "db":
        if not min(a, b, c) > 0:
            return None
        a, b, c = 10 * math.log10(a), 10 * math.log10(b), 10 * math.log10(c)
    else:
        # the three over 2^e of the peak, exactly, so a - 2b + c stays a double (ADR 0811)
        e = math.frexp(b)[1]
        a, b, c = math.ldexp(a, -e), math.ldexp(b, -e), math.ldexp(c, -e)
    curve = a - 2 * b + c
    if not curve < 0:
        return None
    offset = (a - c) / (2 * curve)
    rise = -(a - c) * offset / 4
    delta = float(f[-1] - f[0]) / (f.size - 1)
    # the height from the peak bin's own value, so it is inf only past the doubles (ADR 0811)
    if scale == "db":
        height = peak * 10 ** (rise / 10)
    else:
        with np.errstate(over="ignore"):
            height = float(np.ldexp(b + rise, e))
    return PeakEstimate(float(f[k]) + offset * delta, height, offset)


def peak_widths(
    frequencies: ArrayLike,
    psd: ArrayLike,
    *,
    rel_height: float = 0.5,
    min_prominence: float = 0.0,
) -> list[PeakWidth]:
    """Each spectral peak's width where the PSD crosses ``height - rel_height*prominence``,
    not below its base, interpolated linearly between bins; in order of frequency."""
    r = real(rel_height, "rel_height")
    if not 0 < r <= 1:
        raise ValueError("rel_height must be in (0, 1]")
    peaks = spectral_peaks(frequencies, psd, min_prominence=min_prominence)
    f = reals(frequencies, "frequencies")
    x = [float(v) for v in reals(psd, "psd")]
    n = len(x)
    delta = float(f[-1] - f[0]) / (n - 1)
    out = []
    for p in peaks:
        i = j = p.index
        while x[i - 1] == p.height:
            i -= 1
        while x[j + 1] == p.height:
            j += 1
        # not below the base, where height less prominence can round: the walk ends there
        level = max(p.height - r * p.prominence, _peak_base(x, i, j))
        k = i
        while k > 0 and x[k] > level:
            k -= 1
        lo = k + (level - x[k]) / (x[k + 1] - x[k]) if x[k] <= level else float(k)
        k = j
        while k < n - 1 and x[k] > level:
            k += 1
        hi = k - (level - x[k]) / (x[k - 1] - x[k]) if x[k] <= level else float(k)
        left, right = float(f[0]) + lo * delta, float(f[0]) + hi * delta
        out.append(PeakWidth(p.index, level, left, right, right - left))
    return out


def harmonic_series(
    frequencies: ArrayLike, tolerance: float, *, max_order: int = 10
) -> HarmonicSeries:
    """The candidate ``t_i/m`` that matches the most tones within ``tolerance`` Hz (ties to the
    highest), refined by least squares over its matched tones."""
    t = reals(frequencies, "frequencies")
    if t.ndim != 1 or t.size < 1:
        raise ValueError("frequencies must be a 1-D array of at least one tone")
    if not (np.all(np.isfinite(t)) and np.all(t > 0)):
        raise ValueError("frequencies must be finite and positive")
    tol = real(tolerance, "tolerance")
    if not tol > 0:
        raise ValueError("tolerance must be > 0")
    top = count(max_order, "max_order")
    if top < 1:
        raise ValueError("max_order must be at least 1")
    tones = [float(v) for v in t]

    def orders_for(c: float) -> list[int]:
        out = []
        for v in tones:
            q = v / c + 0.5  # past the orders, or past the doubles, is no match
            m = math.floor(q) if q < top + 1 else 0
            out.append(m if 1 <= m <= top and abs(v - m * c) <= tol else 0)
        return out

    best_c, best_orders, best_n = 0.0, [0] * len(tones), -1
    for v in tones:
        for m in range(1, top + 1):
            c = v / m
            if c == 0:  # matches nothing, and the tone itself at order 1 always does better
                break
            orders = orders_for(c)
            n = sum(1 for o in orders if o)
            if n > best_n or (n == best_n and c > best_c):
                best_c, best_orders, best_n = c, orders, n
    # Σ m t / Σ m² on the matched tones over 2^e, e the exponent of the largest, exactly, so no
    # product leaves the doubles; the fundamental is below that tone (ADR 0804)
    e = math.frexp(max(v for o, v in zip(best_orders, tones, strict=True) if o))[1]
    num = sum(o * math.ldexp(v, -e) for o, v in zip(best_orders, tones, strict=True))
    den = sum(o * o for o in best_orders)
    return HarmonicSeries(math.ldexp(num / den, e), np.array(best_orders, dtype=np.int64), best_n)


def inharmonicity(
    frequencies: ArrayLike, heights: ArrayLike, fundamental: float, orders: ArrayLike
) -> float:
    """``(2/f0)·Σ h|t - m·f0| / Σ h`` over the tones with order ``m >= 1``: 0 for exact
    harmonics, 1 for partials half a fundamental away."""
    t = reals(frequencies, "frequencies")
    h = reals(heights, "heights")
    m = reals(orders, "orders")
    if t.ndim != 1 or h.shape != t.shape or m.shape != t.shape:
        raise ValueError("frequencies, heights and orders must be 1-D arrays of the same length")
    if not (np.all(np.isfinite(t)) and np.all(t > 0)):
        raise ValueError("frequencies must be finite and positive")
    if not (np.all(np.isfinite(h)) and np.all(h >= 0)):
        raise ValueError("heights must be finite and non-negative")
    if not (np.all(np.isfinite(m)) and np.all(m >= 0) and np.all(m == np.floor(m))):
        raise ValueError("orders must be whole numbers >= 0")
    f0 = real(fundamental, "fundamental")
    if not f0 > 0:
        raise ValueError("fundamental must be > 0")
    use = m >= 1
    h, t, m = h[use], t[use], m[use]
    if not (h.size and float(np.max(h)) > 0):
        raise ValueError("the matched tones' heights must sum to more than 0")
    # the heights over 2^e of the largest, as shares of their sum, and the frequencies over 2^k
    # of the fundamental, all exactly but the shares: no step leaves the doubles unless the
    # answer does (ADR 0812)
    w = np.ldexp(h, -_largest_exponent(h))
    w = w / float(np.sum(w))
    k = math.frexp(f0)[1]
    f = math.ldexp(f0, -k)
    with np.errstate(over="ignore"):
        return float(2 / f * np.sum(w * np.abs(np.ldexp(t, -k) - m * f)))


def odd_even_ratio(heights: ArrayLike, orders: ArrayLike) -> float:
    """The power in odd harmonic orders (the fundamental counts as odd) over the power in even
    ones; order 0 is left out, and no even power gives ``inf``."""
    h = reals(heights, "heights")
    m = reals(orders, "orders")
    if h.ndim != 1 or m.shape != h.shape:
        raise ValueError("heights and orders must be 1-D arrays of the same length")
    if not (np.all(np.isfinite(h)) and np.all(h >= 0)):
        raise ValueError("heights must be finite and non-negative")
    if not (np.all(np.isfinite(m)) and np.all(m >= 0) and np.all(m == np.floor(m))):
        raise ValueError("orders must be whole numbers >= 0")
    # each sum over 2^s, s its largest height's exponent past 500, exactly, so neither passes the
    # doubles; the quotient is scaled back once, bit for bit wherever no exponent passed 500
    # (ADR 0825)
    odd, so = _scaled_sum(h[m % 2 == 1])
    even, se = _scaled_sum(h[(m >= 2) & (m % 2 == 0)])
    if even > 0:
        with np.errstate(over="ignore"):  # a ratio past the doubles is inf
            return float(np.ldexp(odd / even, so - se))
    if odd > 0:
        return math.inf
    raise ValueError("the harmonics' heights must sum to more than 0")


def _scaled_sum(x: NDArray[np.float64]) -> tuple[float, int]:
    """``Σ x`` over ``2^s``, and ``s``: the largest value's exponent when it passes 500, else 0, so
    the sum stays within the doubles (ADR 0825)."""
    e = math.frexp(float(np.max(x)))[1] - 1 if x.size else 0
    s = e if e > 500 else 0
    return float(np.sum(np.ldexp(x, -s))), s


def tristimulus(heights: ArrayLike, orders: ArrayLike) -> Tristimulus:
    """The shares of harmonic amplitude ``sqrt(height)`` in order 1, orders 2-4 and orders 5 and
    up; order 0 is left out."""
    h = reals(heights, "heights")
    m = reals(orders, "orders")
    if h.ndim != 1 or m.shape != h.shape:
        raise ValueError("heights and orders must be 1-D arrays of the same length")
    if not (np.all(np.isfinite(h)) and np.all(h >= 0)):
        raise ValueError("heights must be finite and non-negative")
    if not (np.all(np.isfinite(m)) and np.all(m >= 0) and np.all(m == np.floor(m))):
        raise ValueError("orders must be whole numbers >= 0")
    a = np.sqrt(h)
    first = float(np.sum(a[m == 1]))
    second = float(np.sum(a[(m >= 2) & (m <= 4)]))
    third = float(np.sum(a[m >= 5]))
    total = first + second + third
    if not total > 0:
        raise ValueError("the harmonics' heights must sum to more than 0")
    return Tristimulus(first / total, second / total, third / total)


def harmonic_deviation(heights: ArrayLike, orders: ArrayLike) -> float:
    """``Σ|a_m - e_m| / Σ a_m`` over orders ``1..H``, with amplitudes ``a_m = sqrt(Σ height)`` per
    order (0 when missing) and ``e_m`` the mean of ``a_m`` and its neighbours inside ``1..H``."""
    h = reals(heights, "heights")
    m = reals(orders, "orders")
    if h.ndim != 1 or m.shape != h.shape:
        raise ValueError("heights and orders must be 1-D arrays of the same length")
    if not (np.all(np.isfinite(h)) and np.all(h >= 0)):
        raise ValueError("heights must be finite and non-negative")
    if not (np.all(np.isfinite(m)) and np.all(m >= 0) and np.all(m == np.floor(m))):
        raise ValueError("orders must be whole numbers >= 0")
    top = int(np.max(m)) if m.size else 0
    if top < 1:
        raise ValueError("no tone has an order >= 1")
    # the heights over 2^(2k), k half the largest one's exponent past 500, exactly, so no order's
    # power passes the doubles; the amplitudes, over 2^k, only enter as a ratio (ADR 0826)
    e = math.frexp(float(np.max(h)))[1] - 1
    k = e // 2 if e > 500 else 0
    power: dict[int, float] = {}
    for order, height in zip(m.tolist(), np.ldexp(h, -2 * k).tolist(), strict=True):
        if order >= 1:
            power[int(order)] = power.get(int(order), 0.0) + height
    a = {j: math.sqrt(p) for j, p in sorted(power.items())}
    total = 0.0
    for v in a.values():
        total += v
    if not total > 0:
        raise ValueError("the harmonics' heights must sum to more than 0")
    # an order with no amplitude and none beside it matches its envelope, 0, so the sum runs over
    # the orders present and their neighbours only, in order, and a huge order costs nothing
    # (ADR 0826)
    spread = 0.0
    for j in sorted({i + d for i in a for d in (-1, 0, 1) if 1 <= i + d <= top}):
        lo, hi = max(j - 1, 1), min(j + 1, top)  # with one order, both ends are the same: 1
        near = 0.0
        for i in range(lo, hi + 1):
            near += a.get(i, 0.0)
        spread += abs(a.get(j, 0.0) - near / (hi - lo + 1))
    return spread / total


def harmonic_centroid(
    frequencies: ArrayLike, heights: ArrayLike, orders: ArrayLike
) -> HarmonicCentroid:
    """The ``sqrt(height)``-weighted mean of the tone frequencies with order ``>= 1``, and their
    weighted standard deviation about it."""
    t = reals(frequencies, "frequencies")
    h = reals(heights, "heights")
    m = reals(orders, "orders")
    if t.ndim != 1 or h.shape != t.shape or m.shape != t.shape:
        raise ValueError("frequencies, heights and orders must be 1-D arrays of the same length")
    if not (np.all(np.isfinite(t)) and np.all(t > 0)):
        raise ValueError("frequencies must be finite and positive")
    if not (np.all(np.isfinite(h)) and np.all(h >= 0)):
        raise ValueError("heights must be finite and non-negative")
    if not (np.all(np.isfinite(m)) and np.all(m >= 0) and np.all(m == np.floor(m))):
        raise ValueError("orders must be whole numbers >= 0")
    use = m >= 1
    top = float(np.max(h[use])) if np.any(use) else 0.0
    if not top > 0:
        raise ValueError("the matched tones' heights must sum to more than 0")
    # the frequencies over 2^q, exactly, so the largest is in [1, 2): with weights sqrt(h) in
    # [2^-537, 2^512] no sum passes the doubles, and a term below them is far under the largest;
    # the centroid and spread are scaled back once, bit for bit wherever the old sums were normal
    # (ADR 0823)
    q = math.frexp(float(np.max(t[use])))[1] - 1
    a, f = np.sqrt(h[use]), np.ldexp(t[use], -q)
    total = float(np.sum(a))
    centroid = float(np.sum(a * f)) / total
    spread = math.sqrt(float(np.sum(a * (f - centroid) ** 2)) / total)
    return HarmonicCentroid(math.ldexp(centroid, q), math.ldexp(spread, q))


def real_cepstrum(samples: ArrayLike, nfft: int | None = None) -> NDArray[np.float64]:
    """``Re IFFT(ln|FFT(x, nfft)|)``: the real cepstrum, ``nfft`` values (conventions: Spectra,
    Real cepstrum; ADR 0151)."""
    c, s = _scaled_cepstrum(samples, nfft)
    c[0] += s * math.log(2)  # ln|X| of the samples is ln|X| of the scaled ones plus s ln 2
    return c


def _scaled_cepstrum(samples: ArrayLike, nfft: int | None) -> tuple[NDArray[np.float64], int]:
    """The real cepstrum of the samples over ``2^s``, and ``s``: 0 when the largest sample's
    exponent is within 500 of 0, else that exponent, so no bin passes the doubles or loses
    digits as a subnormal, and the samples are as given wherever they could not (ADR 0822)."""
    x = np.asarray(samples)
    if np.iscomplexobj(x):
        raise ValueError("samples must be real")
    x = real_values(x, "samples")
    if x.ndim != 1 or x.shape[0] == 0:
        raise ValueError("samples must be a non-empty one-dimensional array")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    m = x.shape[0] if nfft is None else count(nfft, "nfft")
    if m < x.shape[0]:
        raise ValueError("nfft must be at least len(samples)")
    top = float(np.max(np.abs(x)))
    e = math.frexp(top)[1] - 1 if top > 0 else 0
    s = e if abs(e) > 500 else 0
    magnitude = np.abs(np.fft.fft(np.ldexp(x, -s), m))
    if np.any(magnitude == 0):
        raise ValueError("a spectrum bin is exactly 0, so its log is undefined")
    return np.asarray(np.fft.ifft(np.log(magnitude)).real, dtype=np.float64), s


def minimum_phase(samples: ArrayLike, nfft: int | None = None) -> NDArray[np.float64]:
    """The minimum-phase sequence with the magnitude spectrum of ``samples``, by folding the real
    cepstrum: ``nfft`` values (conventions: Spectra, Minimum phase; ADR 0153)."""
    if nfft is None:
        x = np.asarray(samples)
        n = x.shape[0] if x.ndim == 1 else 0
        if n > 1 << 27:
            raise ValueError("samples past 2^27 have no default nfft: pass nfft")
        nfft = 1 << (max(64, 8 * n) - 1).bit_length()
    # the scaled samples' sequence times 2^s: c[0] adds to every bin of FFT(folded), so its
    # s ln 2 is the factor 2^s on the result, which is past the doubles only if the result is
    # (ADR 0822)
    c, s = _scaled_cepstrum(samples, nfft)
    m = c.shape[0]
    half = (m + 1) // 2
    folded = np.zeros(m)
    folded[0] = c[0]
    folded[1:half] = 2 * c[1:half]
    if m % 2 == 0:
        folded[m // 2] = c[m // 2]
    y = np.fft.ifft(np.exp(np.fft.fft(folded))).real
    with np.errstate(over="ignore"):
        return np.asarray(np.ldexp(y, s), dtype=np.float64)


def mel_filterbank(
    n_filters: int,
    nfft: int,
    sample_rate: float,
    min_frequency: float = 0.0,
    max_frequency: float | None = None,
    *,
    scale: str = "htk",
    area_normalized: bool = False,
) -> NDArray[np.float64]:
    """Triangular filters equally spaced in mel on the ``nfft//2 + 1`` one-sided bins, one row
    per filter (conventions: Spectra, Mel filterbank; ADR 0155)."""
    area_normalized = flag(area_normalized, "area_normalized")
    n = count(n_filters, "n_filters")
    if n < 1:
        raise ValueError("n_filters must be at least 1")
    if count(nfft, "nfft") < 2:
        raise ValueError("nfft must be at least 2")
    fs = real(sample_rate, "sample_rate")
    if not (math.isfinite(fs) and fs > 0):
        raise ValueError("sample_rate must be finite and positive")
    lo = real(min_frequency, "min_frequency")
    hi = fs / 2 if max_frequency is None else real(max_frequency, "max_frequency")
    if not (math.isfinite(lo) and math.isfinite(hi) and 0 <= lo < hi <= fs / 2):
        raise ValueError("need 0 <= min_frequency < max_frequency <= sample_rate/2")
    m_lo = float(units.hz_to_mel(lo, scale=scale))
    m_hi = float(units.hz_to_mel(hi, scale=scale))
    mels = np.array([m_lo + (m_hi - m_lo) * i / (n + 1) for i in range(n + 2)])
    f = np.asarray(units.mel_to_hz(mels, scale=scale), dtype=np.float64)
    # the bins k fs / nfft with fs over 2^s, s its exponent past 500, exactly, so k fs cannot pass
    # the doubles; bit for bit the same inside the band (ADR 0831)
    e = math.frexp(fs)[1] - 1
    s = e if e > 500 else 0
    bins = np.ldexp(np.arange(nfft // 2 + 1) * math.ldexp(fs, -s) / nfft, s)
    weights = np.empty((n, bins.size))
    for i in range(n):
        rising = (bins - f[i]) / (f[i + 1] - f[i])
        falling = (f[i + 2] - bins) / (f[i + 2] - f[i + 1])
        weights[i] = np.maximum(0.0, np.minimum(rising, falling))
        if area_normalized:
            weights[i] *= 2.0 / (f[i + 2] - f[i])
    return weights


def _dct_input(values: ArrayLike, what: str) -> NDArray[np.float64]:
    x = np.asarray(values)
    if np.iscomplexobj(x):
        raise ValueError(f"{what} must be real")
    x = real_values(x, what)
    if x.ndim != 1 or x.shape[0] == 0:
        raise ValueError(f"{what} must be a non-empty one-dimensional array")
    if not np.all(np.isfinite(x)):
        raise ValueError(f"{what} must be finite")
    return x


def _dct_scaled(x: NDArray[np.float64]) -> tuple[NDArray[np.float64], int]:
    """``x`` over ``2^s``, and ``s``: the largest value's exponent when it passes 500, else 0, so
    no partial sum of a DCT passes the doubles before its scale factor (ADR 0828)."""
    big = float(np.max(np.abs(x)))
    e = math.frexp(big)[1] - 1 if big > 0 else 0
    s = e if e > 500 else 0
    return (np.ldexp(x, -s) if s else x), s


def _dct_matrix(n: int) -> NDArray[np.float64]:
    """``C[k, n] = cos(pi k (2n+1) / (2N))`` from one table indexed ``k(2n+1) mod 4N``."""
    table = np.cos(np.pi * np.arange(4 * n) / (2 * n))
    k = np.arange(n)
    return np.asarray(table[np.outer(k, 2 * k + 1) % (4 * n)], dtype=np.float64)


def dct(samples: ArrayLike, *, orthonormal: bool = True) -> NDArray[np.float64]:
    """DCT-II: ``X[k] = s_k sum x[n] cos(pi k (2n+1) / (2N))``, orthonormal or ``s_k = 2``
    (conventions: Spectra, DCT-II; ADR 0156)."""
    orthonormal = flag(orthonormal, "orthonormal")
    x, s = _dct_scaled(_dct_input(samples, "samples"))
    n = x.shape[0]
    out = _dct_matrix(n) @ x
    if orthonormal:
        out[0] *= math.sqrt(1 / n)
        out[1:] *= math.sqrt(2 / n)
    else:
        out *= 2
    with np.errstate(over="ignore"):  # a coefficient past the doubles is inf
        return np.asarray(np.ldexp(out, s), dtype=np.float64)


def idct(coefficients: ArrayLike, *, orthonormal: bool = True) -> NDArray[np.float64]:
    """The exact inverse of ``dct`` with the same scaling, a DCT-III (conventions: Spectra,
    DCT-II; ADR 0156)."""
    orthonormal = flag(orthonormal, "orthonormal")
    c, s = _dct_scaled(_dct_input(coefficients, "coefficients").copy())
    n = c.shape[0]
    if orthonormal:
        c[0] *= math.sqrt(1 / n)
        c[1:] *= math.sqrt(2 / n)
    else:
        c[0] /= 2
        c /= n
    with np.errstate(over="ignore"):  # a sample past the doubles is inf
        return np.asarray(np.ldexp(_dct_matrix(n).T @ c, s), dtype=np.float64)


def mfcc(
    power_spectrum: ArrayLike,
    filterbank: ArrayLike,
    n_coefficients: int,
    *,
    floor: float = 1e-10,
) -> NDArray[np.float64]:
    """Mel-frequency cepstral coefficients of one frame: the first ``n_coefficients`` of the
    orthonormal DCT-II of ``ln(max(W @ P, floor))`` (conventions: Spectra, MFCC; ADR 0157)."""
    p = np.asarray(power_spectrum)
    if np.iscomplexobj(p) or p.ndim != 1 or p.shape[0] == 0:
        raise ValueError("power_spectrum must be a non-empty real one-dimensional array")
    p = real_values(p, "power_spectrum")
    if not np.all(np.isfinite(p)) or np.any(p < 0):
        raise ValueError("power_spectrum must be finite and non-negative")
    w = np.asarray(filterbank)
    if np.iscomplexobj(w) or w.ndim != 2 or w.shape[0] == 0 or w.shape[1] != p.shape[0]:
        raise ValueError("filterbank must have at least one row of len(power_spectrum) weights")
    w = real_values(w, "filterbank")
    if not np.all(np.isfinite(w)) or np.any(w < 0):
        raise ValueError("filterbank weights must be finite and non-negative")
    k = count(n_coefficients, "n_coefficients")
    if not 1 <= k <= w.shape[0]:
        raise ValueError("n_coefficients must be between 1 and the number of filters")
    lo = real(floor, "floor")
    if not (math.isfinite(lo) and lo > 0):
        raise ValueError("floor must be finite and positive")
    # the weights over 2^sw and the power over 2^sp, each its largest value's exponent past 250,
    # exactly, so no product or band sum passes the doubles; ln(max(E, floor)) is then
    # max(ln E' + (sw + sp) ln 2, ln floor), the same to the bit inside the band (ADR 0830)
    sw, sp = _mfcc_scale(w), _mfcc_scale(p)
    with np.errstate(divide="ignore"):  # a band of 0 has log -inf, then the floor
        logs = np.log(np.ldexp(w, -sw) @ np.ldexp(p, -sp)) + (sw + sp) * math.log(2)
    return dct(np.maximum(logs, math.log(lo)))[:k]


def _mfcc_scale(x: NDArray[np.float64]) -> int:
    """The largest value's exponent when it passes 250, else 0 (ADR 0830)."""
    big = float(np.max(x))
    e = math.frexp(big)[1] - 1 if big > 0 else 0
    return e if e > 250 else 0


def delta(frames: ArrayLike, width: int = 2) -> NDArray[np.float64]:
    """HTK delta coefficients of a sequence of feature frames (rows), with the first and last
    frames repeated past the edges (conventions: Spectra, Delta coefficients; ADR 0158)."""
    c = np.asarray(frames)
    if np.iscomplexobj(c) or c.ndim != 2 or c.shape[0] == 0 or c.shape[1] == 0:
        raise ValueError("frames must be a real two-dimensional array with at least one value")
    c = real_values(c, "frames")
    if not np.all(np.isfinite(c)):
        raise ValueError("frames must be finite")
    w = count(width, "width")
    if w < 1:
        raise ValueError("width must be at least 1")
    # the frames over 2^s, s the largest value's exponent past 500, exactly, so no difference or
    # sum passes the doubles; the result is scaled back once, bit for bit inside the band
    # (ADR 0829)
    big = float(np.max(np.abs(c)))
    e = math.frexp(big)[1] - 1 if big > 0 else 0
    s = e if e > 500 else 0
    c = np.ldexp(c, -s) if s else c
    t = np.arange(c.shape[0])
    last = c.shape[0] - 1
    out = np.zeros_like(c)
    for n in range(1, w + 1):
        out += n * (c[np.minimum(t + n, last)] - c[np.maximum(t - n, 0)])
    out = out / (2 * sum(n * n for n in range(1, w + 1)))
    with np.errstate(over="ignore"):  # a delta past the doubles is inf
        return np.asarray(np.ldexp(out, s), dtype=np.float64)


def cepstral_lifter(coefficients: ArrayLike, length: int = 22) -> NDArray[np.float64]:
    """HTK sinusoidal lifter ``(1 + (L/2) sin(pi n / L)) c_n`` on one frame of cepstral
    coefficients (conventions: Spectra, Cepstral liftering; ADR 0159)."""
    c = _dct_input(coefficients, "coefficients")
    lift = count(length, "length")
    if lift < 1:
        raise ValueError("length must be at least 1")
    n = np.arange(c.shape[0])
    return np.asarray((1.0 + lift / 2 * np.sin(np.pi * n / lift)) * c, dtype=np.float64)


def goertzel(
    samples: ArrayLike, sample_rate: float, frequencies: ArrayLike
) -> NDArray[np.complex128]:
    """The unscaled DTFT ``sum x[n] exp(-2 pi i f n / fs)`` at each frequency, by the Goertzel
    recursion (conventions: Goertzel; ADR 0224)."""
    x = _vector(samples, "samples")
    if x.size == 0:
        raise ValueError("samples must not be empty")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    fs = real(sample_rate, "sample_rate")
    if not (fs > 0 and math.isfinite(fs)):
        raise ValueError("sample_rate must be positive and finite")
    f = _vector(frequencies, "frequencies")
    if f.size == 0:
        raise ValueError("frequencies must not be empty")
    if np.iscomplexobj(f):
        raise ValueError("frequencies must be real")
    if not np.all(np.isfinite(f)):
        raise ValueError("frequencies must be finite")
    # from fmod(f, fs)/fs: 2 pi f can overflow or round to a subnormal, and f/fs can overflow
    # (the exact remainder, ADR 0666)
    w = 2.0 * math.pi * (np.fmod(f, fs) / fs)
    c = 2.0 * np.cos(w)
    s1 = np.zeros(f.size, dtype=x.dtype)
    s2 = np.zeros(f.size, dtype=x.dtype)
    for v in x:
        s0 = v + c * s1 - s2
        s2 = s1
        s1 = s0
    turn = np.cos(w) - 1j * np.sin(w)
    phase = np.cos(w * (x.size - 1)) - 1j * np.sin(w * (x.size - 1))
    return np.asarray(phase * (s1 - turn * s2), dtype=np.complex128)


def _subspace_args(
    samples: ArrayLike, sample_rate: float, num_signals: int, order: int
) -> tuple[NDArray[Any], float, int, int]:
    """The samples, rate, ``p`` and ``m`` checked as for MUSIC and ESPRIT."""
    x = _vector(samples, "samples")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    m = count(order, "order")
    if m < 2:
        raise ValueError("order must be at least 2")
    if m > x.size:
        raise ValueError("order must be at most the number of samples")
    p = count(num_signals, "num_signals")
    if not 1 <= p < m:
        raise ValueError("num_signals must be at least 1 and below order")
    fs = real(sample_rate, "sample_rate")
    if not (fs > 0 and math.isfinite(fs)):
        raise ValueError("sample_rate must be positive and finite")
    return x, fs, p, m


def _scaled_correlation(
    x: NDArray[Any], m: int, forward_backward: bool
) -> tuple[NDArray[np.complex128], int]:
    """The snapshot correlation matrix of the samples divided by ``2^e``, and ``e``
    (conventions: MUSIC pseudospectrum)."""
    z = np.asarray(x, dtype=np.complex128)
    top = float(max(np.max(np.abs(z.real)), np.max(np.abs(z.imag))))
    if top == 0:
        raise ValueError("samples must not all be 0")
    # The subspaces do not depend on the scale: divided by 2^e first, so R cannot overflow
    # (ADR 0664).
    e = math.frexp(top)[1] - 1
    z = np.ldexp(z.real, -e) + 1j * np.ldexp(z.imag, -e)
    snaps = np.lib.stride_tricks.sliding_window_view(z, m)
    r = snaps.T @ snaps.conj()
    if forward_backward:
        r = r + r.conj()[::-1, ::-1]
    return np.asarray(r, dtype=np.complex128), e


def _correlation_eigenvectors(
    x: NDArray[Any], m: int, forward_backward: bool
) -> NDArray[np.complex128]:
    """Unit eigenvectors, by ascending eigenvalue, of the snapshot correlation matrix of the
    samples divided by a power of 2 (conventions: MUSIC pseudospectrum)."""
    _, vecs = np.linalg.eigh(_scaled_correlation(x, m, forward_backward)[0])
    return np.asarray(vecs, dtype=np.complex128)


def correlation_eigenvalues(
    samples: ArrayLike, order: int, *, forward_backward: bool = False
) -> NDArray[np.float64]:
    """The ``order`` eigenvalues of the snapshot correlation matrix of the MUSIC pseudospectrum,
    largest first, in sample units squared: their spread separates signal from noise when
    choosing ``num_signals`` (conventions: correlation eigenvalues; ADR 0672)."""
    forward_backward = flag(forward_backward, "forward_backward")
    x = _vector(samples, "samples")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    m = count(order, "order")
    if m < 2:
        raise ValueError("order must be at least 2")
    if m > x.size:
        raise ValueError("order must be at most the number of samples")
    r, e = _scaled_correlation(x, m, forward_backward)
    with np.errstate(over="ignore"):
        lam = np.ldexp(np.linalg.eigvalsh(r)[::-1], 2 * e)
    if not np.all(np.isfinite(lam)):
        raise ValueError("the eigenvalues overflow")
    return np.asarray(lam, dtype=np.float64)


@dataclass(frozen=True, eq=False)
class SignalCountSelection:
    """Wax and Kailath's AIC and MDL for signal counts ``0 ... m - 1`` and the count minimizing
    each (conventions: signal count selection; ADR 0673)."""

    aic: NDArray[np.float64]
    mdl: NDArray[np.float64]
    aic_count: int
    mdl_count: int


def signal_count_selection(eigenvalues: ArrayLike, num_snapshots: int) -> SignalCountSelection:
    """AIC ``-2 N n L_k + 2k(2m - k)`` and MDL ``-N n L_k + k(2m - k) ln(N)/2``, ``L_k`` the log
    of the geometric over the arithmetic mean of the ``n = m - k`` smallest eigenvalues
    (conventions: signal count selection; ADR 0673)."""
    a = np.asarray(eigenvalues)
    if np.iscomplexobj(a):
        raise ValueError("eigenvalues must be real")
    lam = real_values(a, "eigenvalues")
    if lam.ndim != 1 or lam.shape[0] == 0:
        raise ValueError("eigenvalues must be a non-empty one-dimensional array")
    if not np.all(np.isfinite(lam)):
        raise ValueError("eigenvalues must be finite")
    if not np.all(lam > 0):
        raise ValueError("eigenvalues must be positive")
    n_snap = count(num_snapshots, "num_snapshots")
    if n_snap < 1:
        raise ValueError("num_snapshots must be at least 1")
    lam = np.sort(lam)[::-1]
    m = lam.size
    aic = np.empty(m)
    mdl = np.empty(m)
    for k in range(m):
        noise = lam[k:]
        n = m - k
        # Both means relative to the largest noise value: the sum cannot overflow, and equal
        # values give 0 exactly.
        top = float(noise[0])
        ell = float(np.mean(np.log(noise) - math.log(top))) - math.log(
            float(np.sum(noise / top)) / n
        )
        aic[k] = -2.0 * n_snap * n * ell + 2.0 * k * (2 * m - k)
        mdl[k] = -float(n_snap) * n * ell + k * (2 * m - k) * math.log(n_snap) / 2
    return SignalCountSelection(aic, mdl, int(np.argmin(aic)), int(np.argmin(mdl)))


def esprit_frequencies(
    samples: ArrayLike,
    sample_rate: float,
    num_signals: int,
    order: int,
    *,
    forward_backward: bool = False,
    total_least_squares: bool = False,
) -> NDArray[np.float64]:
    """ESPRIT: the ``num_signals`` frequencies in Hz, ascending, from the rotation between the
    shifted halves of the signal subspace of the ``order``-sample snapshot correlation matrix,
    by least squares or total least squares (conventions: ESPRIT frequencies; ADRs 0670 and
    0675)."""
    forward_backward = flag(forward_backward, "forward_backward")
    total_least_squares = flag(total_least_squares, "total_least_squares")
    x, fs, p, m = _subspace_args(samples, sample_rate, num_signals, order)
    lam = _esprit_poles(x, p, m, forward_backward, total_least_squares)
    f = fs * (np.arctan2(lam.imag, lam.real) / (2.0 * math.pi))
    f[f == -0.5 * fs] = 0.5 * fs  # (-fs/2, fs/2]: an angle of -pi is reported as pi
    return np.sort(np.asarray(f, dtype=np.float64))


def _esprit_poles(
    x: NDArray[Any], p: int, m: int, forward_backward: bool, total_least_squares: bool
) -> NDArray[np.complex128]:
    """The eigenvalues of ESPRIT's rotation, real within rounding for real samples
    (conventions: ESPRIT frequencies; ADRs 0670, 0675 and 0712)."""
    vecs = _correlation_eigenvectors(x, m, forward_backward)
    sig = vecs[:, m - p :]
    e1, e2 = sig[:-1], sig[1:]
    if total_least_squares:
        # V: eigenvectors of [E1 E2]^H [E1 E2], largest eigenvalue first; Phi = -V12 V22^-1 has
        # the eigenvalues of its transpose, X with V22^T X = -V12^T (ADR 0675).
        e12 = np.hstack([e1, e2])
        _, v = np.linalg.eigh(e12.conj().T @ e12)
        v = v[:, ::-1]
        phi = np.linalg.solve(v[p:, p:].T, -v[:p, p:].T)
    else:
        phi = np.linalg.solve(e1.conj().T @ e1, e1.conj().T @ e2)
    lam = np.linalg.eigvals(phi)
    if not np.iscomplexobj(x):
        # Real samples: Phi is real up to the eigenvectors' phases, so a lambda within rounding
        # of the real axis is real (ADR 0670).
        lam = np.where(np.abs(lam.imag) <= 2.0**-30 * np.abs(lam), lam.real + 0j, lam)
    return np.asarray(lam, dtype=np.complex128)


def root_music_frequencies(
    samples: ArrayLike,
    sample_rate: float,
    num_signals: int,
    order: int,
    *,
    forward_backward: bool = False,
) -> NDArray[np.float64]:
    """Root-MUSIC: the ``num_signals`` frequencies in Hz, ascending, from the roots nearest the
    unit circle of the MUSIC denominator ``e(z)^H E E^H e(z)`` as a polynomial in ``z``
    (conventions: root-MUSIC frequencies; ADR 0674)."""
    forward_backward = flag(forward_backward, "forward_backward")
    x, fs, p, m = _subspace_args(samples, sample_rate, num_signals, order)
    vecs = _correlation_eigenvectors(x, m, forward_backward)
    noise = vecs[:, : m - p]
    c = noise @ noise.conj().T
    # d_l = sum of C[i, i + l]; d_-l = conj(d_l) exactly, so the roots pair as z and 1/conj(z).
    d = [complex(np.trace(c, offset=lag)) for lag in range(m)]
    coef = [v.conjugate() for v in d[:0:-1]] + [complex(d[0].real)] + d[1:]
    while coef[-1] == 0:  # roots at infinity, paired with roots at 0: neither is a tone
        coef = coef[1:-1]
    n = len(coef) - 1
    if n < p:
        raise ValueError("the noise polynomial has fewer than num_signals roots")
    comp = np.zeros((n, n), dtype=np.complex128)
    comp[0, :] = -np.asarray(coef[-2::-1]) / coef[-1]
    comp[np.arange(1, n), np.arange(n - 1)] = 1.0
    roots = list(np.linalg.eigvals(comp))
    picked = []
    for _ in range(p):
        i = min(range(len(roots)), key=lambda j: abs(1.0 - abs(roots[j])))
        z = roots.pop(i)
        if roots and z != 0:
            # z's partner is the root nearest 1/conj(z); the sum of z and the partner's mirror is
            # 2z for a pair off the circle and the bisector of a double root split along it.
            mirror = z / abs(z) ** 2
            w = roots.pop(min(range(len(roots)), key=lambda j: abs(roots[j] - mirror)))
            if w != 0 and z + w / abs(w) ** 2 != 0:
                z = z + w / abs(w) ** 2
        picked.append(z)
    lam = np.asarray(picked, dtype=np.complex128)
    if not np.iscomplexobj(x):
        # Real samples: within rounding of the real axis is real, as for ESPRIT (ADR 0670).
        lam = np.where(np.abs(lam.imag) <= 2.0**-30 * np.abs(lam), lam.real + 0j, lam)
    f = fs * (np.arctan2(lam.imag, lam.real) / (2.0 * math.pi))
    f[f == -0.5 * fs] = 0.5 * fs  # (-fs/2, fs/2]: an angle of -pi is reported as pi
    return np.sort(np.asarray(f, dtype=np.float64))


def music_pseudospectrum(
    samples: ArrayLike,
    sample_rate: float,
    frequencies: ArrayLike,
    num_signals: int,
    order: int,
    *,
    forward_backward: bool = False,
) -> NDArray[np.float64]:
    """The MUSIC pseudospectrum ``1 / sum |e(f)^H v_k|^2`` over the noise eigenvectors of the
    ``order``-sample snapshot correlation matrix, at each frequency (conventions: MUSIC
    pseudospectrum; ADR 0664)."""
    forward_backward = flag(forward_backward, "forward_backward")
    x, fs, p, m = _subspace_args(samples, sample_rate, num_signals, order)
    steer = _conjugate_steering(frequencies, fs, m)
    vecs = _correlation_eigenvectors(x, m, forward_backward)
    proj = steer @ vecs[:, : m - p]
    with np.errstate(divide="ignore"):
        return np.asarray(1.0 / np.sum(proj.real**2 + proj.imag**2, axis=1), dtype=np.float64)


def _conjugate_steering(frequencies: ArrayLike, fs: float, m: int) -> NDArray[np.complex128]:
    """Rows conj(e(f)) for the checked frequencies, the exact remainder first (ADR 0665): f/fs
    can overflow, and (f/fs)·i can."""
    f = _vector(frequencies, "frequencies")
    if f.size == 0:
        raise ValueError("frequencies must not be empty")
    if np.iscomplexobj(f):
        raise ValueError("frequencies must be real")
    if not np.all(np.isfinite(f)):
        raise ValueError("frequencies must be finite")
    c = np.outer(np.fmod(f, fs) / fs, np.arange(m, dtype=np.float64))
    turn = 2.0 * math.pi * (c - np.rint(c))
    return np.asarray(np.cos(turn) - 1j * np.sin(turn), dtype=np.complex128)


def min_norm_pseudospectrum(
    samples: ArrayLike,
    sample_rate: float,
    frequencies: ArrayLike,
    num_signals: int,
    order: int,
    *,
    forward_backward: bool = False,
) -> NDArray[np.float64]:
    """The minimum-norm pseudospectrum ``1 / |e(f)^H d|^2``, ``d`` the vector of the noise
    subspace with first element 1 and the least norm (conventions: minimum-norm pseudospectrum;
    ADR 0676)."""
    forward_backward = flag(forward_backward, "forward_backward")
    x, fs, p, m = _subspace_args(samples, sample_rate, num_signals, order)
    steer = _conjugate_steering(frequencies, fs, m)
    vecs = _correlation_eigenvectors(x, m, forward_backward)
    noise = vecs[:, : m - p]
    # The noise projector's first column, P u1 = sum v_k conj(v_k[0]); its first element is
    # sum |v_k[0]|^2, real and 0 only when u1 lies in the signal subspace.
    w = noise @ noise[0].conj()
    first = float(np.sum(noise[0].real ** 2 + noise[0].imag ** 2))
    if first == 0.0:
        raise ValueError("the first unit vector lies in the signal subspace (ADR 0676)")
    # 1/|e(f)^H d|^2 with d = w/first, as (first/|e(f)^H w|)^2: d itself can overflow when first
    # is tiny, and the value is at least first/m.
    with np.errstate(divide="ignore", over="ignore"):
        r = first / np.abs(steer @ w)
        return np.asarray(r * r, dtype=np.float64)


def eigenvector_pseudospectrum(
    samples: ArrayLike,
    sample_rate: float,
    frequencies: ArrayLike,
    num_signals: int,
    order: int,
    *,
    forward_backward: bool = False,
) -> NDArray[np.float64]:
    """Johnson's eigenvector-method pseudospectrum ``1 / sum |e(f)^H v_k|^2 / lambda_k`` over the
    noise eigenpairs of the ``order``-sample snapshot correlation matrix, in sample units
    squared (conventions: eigenvector pseudospectrum; ADR 0677)."""
    forward_backward = flag(forward_backward, "forward_backward")
    x, fs, p, m = _subspace_args(samples, sample_rate, num_signals, order)
    steer = _conjugate_steering(frequencies, fs, m)
    r, e = _scaled_correlation(x, m, forward_backward)
    lam, vecs = np.linalg.eigh(r)
    low = float(lam[0])
    if not low > 0:
        raise ValueError("a noise eigenvalue is not positive (ADR 0677)")
    proj = steer @ vecs[:, : m - p]
    # Weighted by lambda_min/lambda_k, in (0, 1]: 1/lambda_k overflows for a subnormal lambda_k.
    s = (proj.real**2 + proj.imag**2) @ (low / lam[: m - p])
    with np.errstate(divide="ignore", over="ignore"):
        return np.asarray(np.ldexp(low / s, 2 * e), dtype=np.float64)


def capon_spectrum(
    samples: ArrayLike,
    sample_rate: float,
    frequencies: ArrayLike,
    order: int,
    *,
    forward_backward: bool = False,
) -> NDArray[np.float64]:
    """Capon's minimum-variance spectrum ``1 / (e(f)^H R^-1 e(f))``, ``R`` the mean
    ``order``-sample snapshot correlation, in sample units squared (conventions: Capon spectrum;
    ADR 0678)."""
    forward_backward = flag(forward_backward, "forward_backward")
    x, fs, _, m = _subspace_args(samples, sample_rate, 1, order)
    k = (x.size - m + 1) * (2 if forward_backward else 1)
    if k < m:
        raise ValueError("there must be at least order snapshots")
    steer = _conjugate_steering(frequencies, fs, m)
    r, e = _scaled_correlation(x, m, forward_backward)
    lam, vecs = np.linalg.eigh(r)
    low = float(lam[0])
    if not low > 0:
        raise ValueError("the correlation matrix is singular (ADR 0678)")
    proj = steer @ vecs
    # R^-1 = sum v_k v_k^H / lambda_k, weighted by lambda_min/lambda_k as in ADR 0677.
    s = (proj.real**2 + proj.imag**2) @ (low / lam)
    with np.errstate(divide="ignore", over="ignore", under="ignore"):
        return np.asarray(np.ldexp(low / s / k, 2 * e), dtype=np.float64)


def exponential_amplitudes(
    samples: ArrayLike, sample_rate: float, frequencies: ArrayLike
) -> NDArray[np.complex128]:
    """The complex amplitudes of exponentials at the given frequencies that fit the samples best
    in least squares, time 0 at the first sample (conventions: exponential amplitudes;
    ADR 0679)."""
    x = _vector(samples, "samples")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    fs = real(sample_rate, "sample_rate")
    if not (fs > 0 and math.isfinite(fs)):
        raise ValueError("sample_rate must be positive and finite")
    f = _vector(frequencies, "frequencies")
    if f.size == 0:
        raise ValueError("frequencies must not be empty")
    if np.iscomplexobj(f):
        raise ValueError("frequencies must be real")
    if not np.all(np.isfinite(f)):
        raise ValueError("frequencies must be finite")
    if f.size > x.size:
        raise ValueError("there must be at least as many samples as frequencies")
    u = np.fmod(f, fs)
    d = np.abs(u[:, None] - u[None, :])
    if np.any(((d == 0) | (d == fs)) & ~np.eye(f.size, dtype=bool)):
        raise ValueError("two frequencies are aliases of each other (ADR 0679)")
    z = np.asarray(x, dtype=np.complex128)
    top = float(max(np.max(np.abs(z.real)), np.max(np.abs(z.imag))))
    if top == 0:
        return np.zeros(f.size, dtype=np.complex128)
    e = math.frexp(top)[1] - 1
    z = np.ldexp(z.real, -e) + 1j * np.ldexp(z.imag, -e)
    cols = _conjugate_steering(f, fs, x.size).conj().T
    a = np.linalg.lstsq(cols, z, rcond=None)[0]
    with np.errstate(over="ignore"):
        return np.asarray(np.ldexp(a.real, e) + 1j * np.ldexp(a.imag, e), dtype=np.complex128)


@dataclass(frozen=True)
class PronyModel:
    """A sum of complex exponentials ``x[n] = sum_k amplitudes[k] * poles[k] ** n``."""

    poles: NDArray[np.complex128]
    amplitudes: NDArray[np.complex128]


def _qr_least_squares(a: NDArray[np.complex128], b: NDArray[np.complex128]) -> NDArray[Any]:
    """The least-squares solution of ``a @ x = b`` by Householder QR (ADR 0711)."""
    q, r = np.linalg.qr(a)
    if np.any(np.diag(r) == 0):
        raise ValueError("the samples do not determine the model (ADR 0711)")
    return np.asarray(np.linalg.solve(r, q.conj().T @ b))


def prony(samples: ArrayLike, order: int) -> PronyModel:
    """The ``order`` poles and complex amplitudes of the sum of exponentials that fits the
    samples, by least-squares linear prediction (conventions: Prony's method; ADR 0711)."""
    x = _vector(samples, "samples")
    p = count(order, "order")
    if p < 1:
        raise ValueError("order must be at least 1")
    if x.size < 2 * p:
        raise ValueError("there must be at least 2 * order samples")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    z, e = _power_scaled(x)
    n = z.size
    # row n - p holds x[n - 1], ..., x[n - p]; the prediction is x[n] + sum a_k x[n - k] = 0
    lagged = np.stack([z[p - k : n - k] for k in range(1, p + 1)], axis=1)
    a = _qr_least_squares(lagged, -z[p:])
    comp = np.zeros((p, p), dtype=np.complex128)
    comp[0, :] = -a
    comp[np.arange(1, p), np.arange(p - 1)] = 1.0
    poles = np.linalg.eigvals(comp).astype(np.complex128)
    if not np.iscomplexobj(x):
        # Real samples: within rounding of the real axis is real, as for ESPRIT (ADR 0670).
        poles = np.where(np.abs(poles.imag) <= 2.0**-30 * np.abs(poles), poles.real + 0j, poles)
    return _exponential_model(z, e, poles)


def esprit_model(
    samples: ArrayLike, num_signals: int, order: int, *, total_least_squares: bool = False
) -> PronyModel:
    """The ``num_signals`` poles and complex amplitudes of the sum of exponentials that fits the
    samples, the poles from ESPRIT's rotation and the amplitudes as in Prony's method
    (conventions: ESPRIT model; ADR 0712)."""
    total_least_squares = flag(total_least_squares, "total_least_squares")
    x, _, p, m = _subspace_args(samples, 1.0, num_signals, order)
    poles = _esprit_poles(x, p, m, False, total_least_squares)
    z, e = _power_scaled(x)
    return _exponential_model(z, e, poles)


def _power_scaled(x: NDArray[Any]) -> tuple[NDArray[np.complex128], int]:
    """The samples divided by ``2^e``, ``e`` the exponent of the largest real or imaginary part
    (0 for all-zero samples), and ``e``."""
    z = np.asarray(x, dtype=np.complex128)
    top = float(max(np.max(np.abs(z.real)), np.max(np.abs(z.imag))))
    e = math.frexp(top)[1] - 1 if top > 0 else 0
    return np.ldexp(z.real, -e) + 1j * np.ldexp(z.imag, -e), e


def _exponential_model(
    z: NDArray[np.complex128], e: int, poles: NDArray[np.complex128]
) -> PronyModel:
    """The poles in the conventions' order and the amplitudes fitting the samples ``z``,
    multiplied back by ``2^e`` (conventions: Prony's method; ADRs 0711 and 0712)."""
    n, p = z.size, poles.size
    angle = np.arctan2(poles.imag, poles.real)
    angle[angle == -math.pi] = math.pi
    poles = poles[np.lexsort((np.abs(poles), angle))]
    powers = np.ones((n, p), dtype=np.complex128)
    for i in range(1, n):
        powers[i] = powers[i - 1] * poles
    h = _qr_least_squares(powers, z)
    with np.errstate(over="ignore"):
        amps = np.ldexp(h.real, e) + 1j * np.ldexp(h.imag, e)
    return PronyModel(poles, np.asarray(amps, dtype=np.complex128))


def sliding_dft(samples: ArrayLike, length: int, k: int) -> NDArray[np.complex128]:
    """DFT bin ``k`` of the ``length`` samples ending at each sample, zeros before the start, by
    the sliding-DFT recursion (conventions: Sliding DFT; ADR 0231)."""
    x = _vector(samples, "samples")
    if x.size == 0:
        raise ValueError("samples must not be empty")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    n = count(length, "length")
    if n < 1:
        raise ValueError("length must be at least 1")
    b = count(k, "k")
    if not 0 <= b < n:
        raise ValueError("k must be in 0 ... length - 1")
    theta = 2.0 * math.pi * b / n
    w = complex(math.cos(theta), math.sin(theta))
    xs = [complex(v) for v in x]
    out = np.zeros(x.size, dtype=np.complex128)
    s = 0j
    for i, v in enumerate(xs):
        old = xs[i - n] if i >= n else 0j
        s = ((s + v) - old) * w
        out[i] = s
    return out


def find_tones(
    frequencies: ArrayLike,
    psd: ArrayLike,
    count: int,
    *,
    min_prominence: float = 0.0,
    scale: str = "db",
) -> list[Tone]:
    """The ``count`` most prominent spectral peaks, each with its frequency and height
    interpolated on ``scale``; most prominent first, ties to the lower frequency."""
    if scale not in ("db", "linear"):
        raise ValueError('scale must be "db" or "linear"')
    wanted = _checks.count(count, "count")
    if wanted < 1:
        raise ValueError("count must be at least 1")
    peaks = spectral_peaks(frequencies, psd, min_prominence=min_prominence)
    ranked = sorted(peaks, key=lambda p: -p.prominence)[:wanted]
    f = reals(frequencies, "frequencies")
    x = reals(psd, "psd")
    out = []
    for p in ranked:
        v = _vertex(f, x, p.index, scale)
        if v is None:
            out.append(Tone(p.index, p.frequency, p.height, p.prominence))
        else:
            out.append(Tone(p.index, v.frequency, v.height, p.prominence))
    return out


def band_energy_ratio(
    frequencies: ArrayLike,
    psd: ArrayLike,
    split: float,
    *,
    band: ArrayLike | None = None,
    span: Span | ArrayLike | None = None,
) -> BandEnergyRatio:
    """The PSD's power above ``split`` (Hz) over its power below, the PSD taken as constant over
    each bin, over ``band = (low, high)`` in Hz (the whole spectrum by default)."""
    s = real(split, "split")
    d, left, right = _densities(frequencies, psd, span)
    lo, hi = _band_edges(band, left, right)
    if not lo < s < hi:
        raise ValueError("split must be strictly inside the band")
    below = np.maximum(np.minimum(right, s) - np.maximum(left, lo), 0.0)
    above = np.maximum(np.minimum(right, hi) - np.maximum(left, s), 0.0)
    # the overlaps over the power of 2 of their largest, and each side's densities over the power
    # of 2 of its own largest, exactly; the two powers scaled back, and the ratio taken from the
    # scaled ones (ADR 0815)
    ew = _largest_exponent(np.maximum(below, above))
    el, eh = _largest_exponent(d[below > 0]), _largest_exponent(d[above > 0])
    low = float(np.sum(np.ldexp(np.where(below > 0, d, 0.0), -el) * np.ldexp(below, -ew)))
    high = float(np.sum(np.ldexp(np.where(above > 0, d, 0.0), -eh) * np.ldexp(above, -ew)))
    if not low + high > 0:
        raise ValueError("the band has no power")
    out = math.ldexp(low, el + ew), math.ldexp(high, eh + ew)
    if low == 0:
        return BandEnergyRatio(*out, math.inf, math.inf)
    if high == 0:
        return BandEnergyRatio(*out, 0.0, -math.inf)
    with np.errstate(over="ignore", under="ignore"):
        ratio = float(np.ldexp(high / low, eh - el))
    return BandEnergyRatio(*out, ratio, _ratio_db(high, low, eh - el))


def harmonic_to_noise(
    frequencies: ArrayLike, psd: ArrayLike, fundamental: float, half_width: float
) -> HarmonicToNoise:
    """The bin power within ``half_width`` Hz of a harmonic ``m*fundamental`` (``m >= 1``) over
    the bin power everywhere else, DC included; whole bins, never split."""
    f0 = real(fundamental, "fundamental")
    if not f0 > 0:
        raise ValueError("fundamental must be > 0")
    w = real(half_width, "half_width")
    if not (0 <= w and 2 * w < f0):  # f0/2 rounds to 0 for f0 = 2^-1074 (ADR 0824)
        raise ValueError("half_width must be >= 0 and below half the fundamental")
    power, _, _, s = _scaled_bins(frequencies, psd, None)  # over 2^s (ADR 0815)
    f = reals(frequencies, "frequencies")
    # the distance to the nearest multiple of f0, exactly, without f/f0 or m*f0, which pass the
    # doubles: fmod is exact, and so is f0 - r for r >= f0/2; m >= 1 is 2f >= f0 (ADR 0824)
    r = np.fmod(f, f0)
    with np.errstate(over="ignore"):  # 2f past the doubles is past f0
        near = (2 * f >= f0) & (np.minimum(r, f0 - r) <= w)
    harmonic = float(np.sum(power[near]))
    noise = float(np.sum(power[~near]))
    if not harmonic + noise > 0:
        raise ValueError("the spectrum has no power")
    out = math.ldexp(harmonic, s), math.ldexp(noise, s)
    if noise == 0:
        return HarmonicToNoise(*out, math.inf, math.inf)
    if harmonic == 0:
        return HarmonicToNoise(*out, 0.0, -math.inf)
    return HarmonicToNoise(*out, harmonic / noise, _ratio_db(harmonic, noise))


def _ratio_db(num: float, den: float, shift: int = 0) -> float:
    """10 log10(2^shift num/den) for positive num and den: from the quotient when it is a normal
    double, else from the difference of the logs, so a ratio past the doubles is still finite (ADR
    0809, 0815)."""
    with np.errstate(over="ignore", under="ignore"):
        q = float(np.ldexp(num / den, shift))
    if sys.float_info.min <= q < math.inf:
        return 10 * math.log10(q)
    return 10 * (math.log10(num) - math.log10(den) + shift * math.log10(2))


def _fill(w: NDArray[np.float64], d: NDArray[np.float64], width: float) -> float:
    """The mean of ``d`` over the first ``width`` of the widths ``w``, in order: the densities
    taken over the power of 2 of the largest of them, exactly, and the mean scaled back (ADR
    0815)."""
    taken = 0.0
    parts: list[float] = []
    for wi in w:
        t = min(float(wi), width - taken)
        if not t > 0:
            break
        parts.append(t)
        taken += t
    e = _largest_exponent(d[: len(parts)])
    acc = 0.0
    for t, di in zip(parts, np.ldexp(d[: len(parts)], -e), strict=True):
        acc += t * float(di)
    with np.errstate(over="ignore"):
        return float(np.ldexp(acc / width, e))


def spectral_contrast(
    frequencies: ArrayLike,
    psd: ArrayLike,
    *,
    band: ArrayLike | None = None,
    span: Span | ArrayLike | None = None,
    fraction: float = 0.2,
) -> SpectralContrast:
    """The mean PSD over the loudest and the quietest ``fraction`` of the band's width, and their
    ratio in dB, the PSD taken as constant over each bin, over ``band = (low, high)`` in Hz (the
    whole spectrum by default)."""
    q = real(fraction, "fraction")
    if not 0 < q <= 0.5:
        raise ValueError("fraction must be in (0, 1/2]")
    d, left, right = _densities(frequencies, psd, span)
    lo, hi = _band_edges(band, left, right)
    a, b = np.maximum(left, lo), np.minimum(right, hi)
    keep = b > a
    w, d = (b - a)[keep], d[keep]
    if not np.any(d > 0):
        raise ValueError("the band has no power")
    w = np.ldexp(w, -_largest_exponent(w))  # the widths over a power of 2, exactly (ADR 0815)
    width = q * float(np.sum(w))
    up = np.argsort(d, kind="stable")
    down = up[::-1]
    peak, valley = _fill(w[down], d[down], width), _fill(w[up], d[up], width)
    db = math.inf if valley == 0 else _ratio_db(peak, valley)
    return SpectralContrast(peak, valley, db)


def spectral_entropy(
    frequencies: ArrayLike,
    psd: ArrayLike,
    *,
    band: ArrayLike | None = None,
    span: Span | ArrayLike | None = None,
) -> SpectralEntropy:
    """The differential entropy of the PSD, taken as constant over each bin and normalized to
    unit power, over ``band = (low, high)`` in Hz (the whole spectrum by default)."""
    d, left, right = _densities(frequencies, psd, span)  # ADR 0815
    lo, hi = _band_edges(band, left, right)
    a, b = np.maximum(left, lo), np.minimum(right, hi)
    keep = b > a
    a, b, d = a[keep], b[keep], d[keep]
    # The axis over 2^s, s the exponent of the farther band edge, and the densities over 2^e of
    # their largest, both exactly, so the unit-power densities stay inside the doubles; then
    # h = h' + s ln 2 and the width is e^h' 2^s, inf only past the doubles (ADR 0810).
    s = _largest_exponent(np.array([lo, hi]))
    a, b, lo, hi = np.ldexp(a, -s), np.ldexp(b, -s), math.ldexp(lo, -s), math.ldexp(hi, -s)
    d = np.ldexp(d, -_largest_exponent(d))
    total = float(np.sum(d * (b - a)))
    if not total > 0:
        raise ValueError("the band has no power")
    live = d > 0
    p = d[live] / total
    h = -float(np.sum(p * (b[live] - a[live]) * np.log(p)))
    width = math.exp(h)
    with np.errstate(over="ignore"):
        scaled = float(np.ldexp(width, s))
    # at most 1 exactly (Jensen); the rounding of e^h' alone could pass it
    return SpectralEntropy(h + s * math.log(2), scaled, min(width / (hi - lo), 1.0))


def spectral_flux(
    frequencies: ArrayLike,
    previous: ArrayLike,
    current: ArrayLike,
    *,
    band: ArrayLike | None = None,
    span: Span | ArrayLike | None = None,
    normalize: bool = True,
    rectify: bool = True,
) -> float:
    """The L2 distance between two PSD frames taken as constant over each bin, over ``band =
    (low, high)`` in Hz (the whole spectrum by default); each frame scaled to unit power with
    ``normalize``, only rises counted with ``rectify`` (conventions: Spectra, Spectral flux; ADR
    0129)."""
    normalize = flag(normalize, "normalize")
    rectify = flag(rectify, "rectify")
    # The widths over 2^v, v even, the exponent of the widest rounded down; with normalize the
    # densities over 2^e of their largest before the power, both exactly, so the power and the
    # unit-power densities stay inside the doubles; then the rises over 2^r of the largest, so
    # their squares do; the flux is scaled back at the end (ADR 0807).
    frames = []
    v = 0
    # both frames before the band, as C# checks them
    dens = [_densities(frequencies, x, span) for x in (previous, current)]  # ADR 0816
    for d, left, right in dens:
        lo, hi = _band_edges(band, left, right)
        a, b = np.maximum(left, lo), np.minimum(right, hi)
        keep = b > a
        w, d = (b - a)[keep], d[keep]
        v = _largest_exponent(w) & ~1
        w = np.ldexp(w, -v)
        if normalize:
            d = np.ldexp(d, -_largest_exponent(d))
            total = float(np.sum(d * w))
            if not total > 0:
                raise ValueError("with normalize, each frame needs power in the band")
            d = d / total  # the unit-power densities times 2^v
        frames.append(d)
    delta = frames[1] - frames[0]
    if rectify:
        delta = np.maximum(delta, 0.0)
    r = _largest_exponent(delta)
    delta = np.ldexp(delta, -r)
    flux = math.sqrt(float(np.sum(delta * delta * w)))
    with np.errstate(over="ignore"):
        return float(np.ldexp(flux, r - v // 2 if normalize else r + v // 2))


def spectral_variation(
    frequencies: ArrayLike,
    previous: ArrayLike,
    current: ArrayLike,
    *,
    band: ArrayLike | None = None,
    span: Span | ArrayLike | None = None,
) -> float:
    """One minus the normalized correlation of two PSD frames taken as constant over each bin,
    over ``band = (low, high)`` in Hz (the whole spectrum by default) (conventions: Spectra,
    Spectral variation; ADR 0131)."""
    frames = []
    for x in (previous, current):
        d, left, right = _densities(frequencies, x, span)  # ADR 0816
        lo, hi = _band_edges(band, left, right)
        a, b = np.maximum(left, lo), np.minimum(right, hi)
        keep = b > a
        w, d = (b - a)[keep], d[keep]
        # The variation does not depend on either frame's scale: each divided by 2^e, the
        # exponent of its largest density, exactly, so no product leaves the doubles (ADR 0690).
        d = np.ldexp(d, -_largest_exponent(d))
        # Nor on the widths' scale: they are divided by 2^e of the widest, exactly, so the product
        # of the two squared norms neither overflows nor underflows on a wide or narrow axis
        # (ADR 0805).
        w = np.ldexp(w, -_largest_exponent(w))
        if not float(np.sum(d * w)) > 0:
            raise ValueError("each frame needs power in the band")
        frames.append(d)
    d0, d1 = frames
    cross = float(np.sum(d0 * d1 * w))
    return 1.0 - cross / math.sqrt(float(np.sum(d0 * d0 * w)) * float(np.sum(d1 * d1 * w)))


def _densities(
    frequencies: ArrayLike, psd: ArrayLike, span: Span | ArrayLike | None
) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64]]:
    """Each bin's density, its power over its width, and the bin edges, clipped to span: from the
    scaled bins, so no density is lost where ``psd*delta`` is subnormal (ADR 0814)."""
    power, left, right, s = _scaled_bins(frequencies, psd, span)
    return power / np.ldexp(right - left, -s), left, right


def _weights(
    w: NDArray[np.float64], d: NDArray[np.float64]
) -> tuple[NDArray[np.float64], NDArray[np.float64], int]:
    """The widths and densities over the powers of 2 of their largest, exactly, and the densities'
    exponent: no product of the two leaves the doubles unless it is ``2**-1022`` below the
    largest (ADR 0814)."""
    e = _largest_exponent(d)
    return np.ldexp(w, -_largest_exponent(w)), np.ldexp(d, -e), e


def spectral_irregularity(
    frequencies: ArrayLike,
    psd: ArrayLike,
    *,
    band: ArrayLike | None = None,
    span: Span | ArrayLike | None = None,
) -> float:
    """How jagged the PSD is from bin to bin: the squared jumps between neighbouring pieces,
    each weighted by the two pieces' mean width, over the PSD's squared norm (conventions:
    Spectra, Spectral irregularity; ADR 0132)."""
    d, left, right = _densities(frequencies, psd, span)
    lo, hi = _band_edges(band, left, right)
    a, b = np.maximum(left, lo), np.minimum(right, hi)
    keep = b > a
    w, d = (b - a)[keep], d[keep]
    if d.size < 2:
        raise ValueError("the band must hold at least two bins")
    if not np.any(d > 0):
        raise ValueError("the band has no power")
    # The ratio does not depend on the PSD's scale: divided by 2^e, the exponent of the largest
    # density, exactly, so no square leaves the doubles (ADR 0659); nor on the widths' (ADR 0814).
    w, d, _ = _weights(w, d)
    jumps = float(np.sum(np.diff(d) ** 2 * (w[:-1] + w[1:]) / 2))
    return jumps / float(np.sum(d * d * w))


def spectral_flatness(
    frequencies: ArrayLike,
    psd: ArrayLike,
    *,
    band: ArrayLike | None = None,
    span: Span | ArrayLike | None = None,
) -> SpectralFlatness:
    """The PSD's geometric mean over its arithmetic mean across ``band = (low, high)`` in Hz (the
    whole spectrum by default), each bin weighted by its overlap with the band."""
    d, left, right = _densities(frequencies, psd, span)
    lo, hi = _band_edges(band, left, right)
    w = np.clip(np.minimum(right, hi) - np.maximum(left, lo), 0.0, None)
    keep = w > 0
    w, d = w[keep], d[keep]
    u, du, e = _weights(w, d)  # the mean over 2^e, scaled back (ADR 0814)
    w, total = u, float(np.sum(u))
    arith = math.ldexp(float(np.sum(u * du)) / total, e)
    if not arith > 0:
        raise ValueError("the band has no power")
    if np.any(d == 0):
        return SpectralFlatness(0.0, arith, 0.0, -math.inf)
    # d = m 2^e: the exponents relative to A's are whole, so the mean log is exact in them and
    # its rounding scales with the spread, not with |ln d| (ADR 0703)
    ln2 = math.log(2.0)
    mant, ex = np.frexp(d)
    ma, ea = math.frexp(arith)
    t = float(np.sum(w * (np.log(mant) + (ex - ea) * ln2))) / total  # ln G - ea ln 2
    lr = min(t - math.log(ma), 0.0)  # ln(G/A), at most 0 by the AM-GM inequality
    j = round(t / ln2)
    geo = min(math.ldexp(math.exp(t - j * ln2), ea + j), arith)
    return SpectralFlatness(geo, arith, math.exp(lr), 10 * lr / math.log(10))


def spectral_rolloff(
    frequencies: ArrayLike,
    psd: ArrayLike,
    fraction: float,
    *,
    band: ArrayLike | None = None,
    span: Span | ArrayLike | None = None,
) -> float:
    """The frequency in Hz below which ``fraction`` of the band's power lies, the PSD taken as
    constant over each bin (conventions: Spectra, Spectral rolloff; ADR 0124)."""
    q = real(fraction, "fraction")
    if not 0 < q <= 1:
        raise ValueError("fraction must be in (0, 1]")
    d, left, right = _densities(frequencies, psd, span)
    lo, hi = _band_edges(band, left, right)
    a, b = np.maximum(left, lo), np.minimum(right, hi)
    keep = b > a
    a, b, d = a[keep], b[keep], d[keep]
    # the pieces over 2^(ew + e), exactly, the offset in a bin scaled back by 2^ew (ADR 0814)
    ew = _largest_exponent(b - a)
    u, d, _ = _weights(b - a, d)
    pieces = d * u
    total = float(np.sum(pieces))
    if not total > 0:
        raise ValueError("the band has no power")
    target = q * total
    running = 0.0
    for k in range(a.size):
        after = running + float(pieces[k])
        if after >= target:
            at = float(a[k]) + math.ldexp((target - running) / float(d[k]), ew)
            return min(max(at, float(a[k])), float(b[k]))
        running = after
    k = int(np.flatnonzero(pieces > 0)[-1])  # rounding left the running sum short of 1·power
    return float(b[k])


def spectral_crest(
    frequencies: ArrayLike,
    psd: ArrayLike,
    *,
    band: ArrayLike | None = None,
    span: Span | ArrayLike | None = None,
) -> SpectralCrest:
    """The PSD's peak over its mean across ``band = (low, high)`` in Hz (the whole spectrum by
    default), the mean weighted by each bin's overlap with the band."""
    d, left, right = _densities(frequencies, psd, span)
    lo, hi = _band_edges(band, left, right)
    w = np.clip(np.minimum(right, hi) - np.maximum(left, lo), 0.0, None)
    keep = w > 0
    w, d = w[keep], d[keep]
    u, du, e = _weights(w, d)  # the mean over 2^e, scaled back (ADR 0814)
    mean = math.ldexp(float(np.sum(u * du)) / float(np.sum(u)), e)
    if not mean > 0:
        raise ValueError("the band has no power")
    peak = float(np.max(d))
    return SpectralCrest(peak, mean, peak / mean, 10 * (math.log10(peak) - math.log10(mean)))


@dataclass(frozen=True)
class DbBandwidth:
    """Where the PSD falls ``drop_db`` below its peak (conventions: Spectra, x dB bandwidth; ADR
    0122). Frequencies are in the PSD's axis."""

    peak_frequency: float
    peak_psd: float
    lower: float
    upper: float
    bandwidth: float


def db_bandwidth(
    frequencies: ArrayLike, psd: ArrayLike, drop_db: float, *, band: ArrayLike | None = None
) -> DbBandwidth:
    """The span between the first points either side of the peak where the PSD has fallen
    ``drop_db`` below it, interpolated linearly in power between bins."""
    drop = real(drop_db, "drop_db")
    if not drop > 0:
        raise ValueError("drop_db must be positive")
    _bins(frequencies, psd, None)
    f = reals(frequencies, "frequencies")
    p = reals(psd, "psd")
    if band is None:
        idx = np.arange(f.size)
    else:
        b = reals(band, "band")
        if b.shape != (2,) or not np.all(np.isfinite(b)):
            raise ValueError("band must be (low, high) with finite edges")
        if not b[0] < b[1]:
            raise ValueError("band low must be below band high")
        idx = np.flatnonzero((f >= b[0]) & (f <= b[1]))
        if idx.size == 0:
            raise ValueError("no bin lies in the band")
    first, last = int(idx[0]), int(idx[-1])
    k = first + int(np.argmax(p[first : last + 1]))
    peak = float(p[k])
    if not peak > 0:
        raise ValueError("the band has no power")
    t = peak * 10.0 ** (-drop / 10)
    delta = float(f[-1] - f[0]) / (f.size - 1)

    def edge(step: int) -> float:
        i = k + step
        while first <= i <= last:
            if p[i] == t:  # on the threshold: the edge, even beside a tied peak (ADR 0819)
                return float(f[i])
            if p[i] < t:
                j = i - step  # the neighbour towards the peak, above t
                frac = (t - p[i]) / (p[j] - p[i])
                return float(f[i] - step * frac * delta)
            i += step
        raise ValueError(f"the PSD does not fall {drop} dB below the peak within the band")

    lower, upper = edge(-1), edge(+1)
    return DbBandwidth(float(f[k]), peak, lower, upper, upper - lower)


def acpr_rrc(
    frequencies: ArrayLike,
    psd: ArrayLike,
    center: float,
    symbol_rate: float,
    alpha: float,
    offsets: ArrayLike,
    *,
    span: Span | ArrayLike | None = None,
) -> Acpr:
    """ACPR with every channel weighted by a root-raised-cosine filter's ``|H(f)|^2`` (peak 1,
    roll-off ``alpha``, at ``symbol_rate``), each bin's power weighted at its center
    (conventions: Spectra, ACPR; ADR 0111)."""
    c = real(center, "center")
    rs = real(symbol_rate, "symbol_rate")
    a = real(alpha, "alpha")
    if not rs > 0:
        raise ValueError("symbol_rate must be positive")
    if not 0 < a <= 1:
        raise ValueError("alpha must be in (0, 1]")
    o = reals(offsets, "offsets")
    if o.ndim != 1 or o.size == 0 or not np.all(np.isfinite(o) & (o > 0)):
        raise ValueError("offsets must be a non-empty list of finite values > 0")
    power, left, right, s = _scaled_bins(frequencies, psd, span)  # over 2^s (ADR 0817)
    f = reals(frequencies, "frequencies")
    slack = 1e-9 * float(np.max(right - left))  # rounding in center +- offset +- support
    edge = (1 + a) * rs / 2
    er = math.frexp(rs)[1] - 1
    rs_r = math.ldexp(rs, -er)
    flat_r, edge_r = (1 - a) * rs_r / 2, (1 + a) * rs_r / 2

    def channel(at: float) -> tuple[float, int]:
        if at - edge < left[0] - slack or at + edge > right[-1] + slack:
            raise ValueError(
                f"channel [{at - edge}, {at + edge}] leaves the spectrum [{left[0]}, {right[-1]}]"
            )
        # the distances and the symbol rate over the power of 2 of the rate, exactly, so the taper
        # is not taken on subnormals (ADR 0817)
        with np.errstate(over="ignore", invalid="ignore"):  # far bins: inf, then a weight of 0
            x = np.ldexp(np.abs(f - at), -er)
            taper = 0.5 * (1 + np.cos(np.pi * (x - flat_r) / (a * rs_r)))
        g = np.where(x <= flat_r, 1.0, np.where(x < edge_r, taper, 0.0))
        return _channel(power, g, np.ones_like(g), s)

    main = channel(c)
    if not main[0] > 0:
        raise ValueError("the main channel has no power")
    return _acpr(main, [channel(c - v) for v in o], [channel(c + v) for v in o])


def channel_power(
    frequencies: ArrayLike,
    psd: ArrayLike,
    low: float,
    high: float,
    *,
    span: Span | ArrayLike | None = None,
) -> float:
    """PSD integrated over ``[low, high]``; bins count by the part of their width inside.

    ``span`` clips the outer bins, as for ``occupied_bandwidth``.
    """
    lo, hi = real(low, "low"), real(high, "high")
    if not lo < hi:
        raise ValueError("need finite low < high")
    power, left, right, s = _scaled_bins(frequencies, psd, span)  # over 2^s (ADR 0817)
    overlap = np.clip(np.minimum(right, hi) - np.maximum(left, lo), 0.0, None)
    return _scaled_back(*_channel(power, overlap, right - left, s))


def analytic_signal(samples: ArrayLike) -> NDArray[np.complex128]:
    """The analytic signal ``ifft(fft(x) W)`` with Marple's weights: 1 at DC and at N/2, 2 for
    the positive bins, 0 for the negative (conventions: Analytic signal; ADR 0185)."""
    x = np.asarray(samples)
    if x.ndim != 1 or x.shape[0] == 0 or np.iscomplexobj(x):
        raise ValueError("samples must be a non-empty one-dimensional real array")
    x = real_values(x, "samples")
    if not np.all(np.isfinite(x)):
        raise ValueError("samples must be finite")
    n = x.shape[0]
    top = float(np.max(np.abs(x)))
    e = max(math.frexp(top)[1] - 1, 0)  # scaled down only, past 2 (ADR 0633)
    twice = 2 * np.arange(n)
    w = np.where(twice < n, 2.0, np.where(twice == n, 1.0, 0.0))
    w[0] = 1.0
    z = np.fft.ifft(np.fft.fft(np.ldexp(x, -e)) * w)
    out = np.empty(n, dtype=np.complex128)
    out.real = x  # Re z = x exactly, so it cannot round past the doubles (ADR 0975)
    with np.errstate(over="ignore"):  # +-inf past the doubles, without a warning (ADR 0685)
        out.imag = np.ldexp(z.imag, e)
    return out


def _each_by_power_of_2(z: NDArray[np.complex128]) -> NDArray[np.complex128]:
    """Each value of ``z`` times the power of 2 that brings its larger real or imaginary
    magnitude into [1, 2), zeros unchanged, so no product of two values overflows or
    underflows; the scaling is exact and leaves every angle as it was (ADR 0633)."""
    top = np.maximum(np.abs(z.real), np.abs(z.imag))
    e = np.where(top > 0, np.frexp(top)[1] - 1, 0)
    out = np.empty(z.shape, dtype=np.complex128)
    out.real, out.imag = np.ldexp(z.real, -e), np.ldexp(z.imag, -e)
    return out


def frequency_shift(samples: ArrayLike, shift: float, sample_rate: float) -> NDArray[np.float64]:
    """Move every component by ``shift`` Hz: ``Re(z e^{j 2 pi shift n / fs})`` with ``z`` the
    analytic signal (conventions: Frequency shifter; ADR 0301)."""
    f = real(shift, "shift")
    fs = real(sample_rate, "sample_rate")
    if not fs > 0:
        raise ValueError("sample_rate must be positive and finite")
    z = analytic_signal(samples)
    # The exact remainder first (ADR 0667): n/fs and shift/fs can overflow
    theta = (2 * math.pi * (math.fmod(f, fs) / fs)) * np.arange(z.shape[0], dtype=np.float64)
    y: NDArray[np.float64] = z.real * np.cos(theta) - z.imag * np.sin(theta)
    return y


def instantaneous_frequency(samples: ArrayLike, sample_rate: float) -> NDArray[np.float64]:
    """The instantaneous frequency ``fs/(2 pi) arg(z[n+1] conj z[n])`` in Hz, ``N - 1`` values,
    with ``z`` the analytic signal (conventions: Instantaneous frequency; ADR 0187)."""
    fs = real(sample_rate, "sample_rate")
    if not fs > 0:
        raise ValueError("sample_rate must be positive and finite")
    z = analytic_signal(samples)
    if z.shape[0] < 2:
        raise ValueError("samples must hold at least two values")
    z = _each_by_power_of_2(z)
    w = z[1:] * np.conj(z[:-1])
    return np.asarray(np.arctan2(w.imag, w.real) * (fs / (2 * math.pi)), dtype=np.float64)
