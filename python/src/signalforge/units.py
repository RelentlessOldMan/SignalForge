"""Unit conversions: dB, dBm, voltage and power. Definitions in docs/conventions.md."""

from __future__ import annotations

import math
from collections.abc import Callable

import numpy as np
from numpy.typing import ArrayLike, NDArray

from ._checks import count, positive, real

#: Default reference impedance in ohms.
DEFAULT_IMPEDANCE = 50.0


def _non_negative(x: ArrayLike, what: str) -> NDArray[np.float64]:
    a = np.asarray(x, dtype=np.float64)
    if np.any(np.isnan(a)) or np.any(a < 0):
        raise ValueError(f"{what} must be non-negative")
    return a


#: The smallest normal double: a product or quotient below it, or past the largest, has lost
#: digits, and the dBm conversions take another route there (ADR 0998).
_MIN_NORMAL = 2.0**-1022


def _far(q: NDArray[np.float64], x: NDArray[np.float64]) -> NDArray[np.bool_]:
    """Where the intermediate ``q`` left the normal doubles though ``x`` did not cause it."""
    return np.isfinite(x) & ((q < _MIN_NORMAL) | np.isinf(q))


def _out(a: NDArray[np.float64]) -> NDArray[np.float64] | float:
    return float(a) if a.ndim == 0 else a


def _log10(a: NDArray[np.float64]) -> NDArray[np.float64]:
    with np.errstate(divide="ignore"):
        return np.log10(a)


def lin_to_db(ratio: ArrayLike) -> NDArray[np.float64] | float:
    """Power ratio to dB: ``10*log10(ratio)``. Zero gives -inf; negative raises ``ValueError``."""
    return _out(10.0 * _log10(_non_negative(ratio, "power ratio")))


def db_to_lin(db: ArrayLike) -> NDArray[np.float64] | float:
    """dB to power ratio: ``10**(db/10)``."""
    return _out(np.power(10.0, np.asarray(db, dtype=np.float64) / 10.0))


def amp_to_db(ratio: ArrayLike) -> NDArray[np.float64] | float:
    """Amplitude ratio to dB: ``20*log10(ratio)``. Zero gives -inf; negative raises ValueError."""
    return _out(20.0 * _log10(_non_negative(ratio, "amplitude ratio")))


def db_to_amp(db: ArrayLike) -> NDArray[np.float64] | float:
    """dB to amplitude ratio: ``10**(db/20)``."""
    return _out(np.power(10.0, np.asarray(db, dtype=np.float64) / 20.0))


def w_to_dbm(watts: ArrayLike) -> NDArray[np.float64] | float:
    """Power in watts to dBm."""
    w = _non_negative(watts, "power")
    with np.errstate(over="ignore"):
        q = w / 1e-3
    # past the doubles, the sum of the logs (ADR 0998)
    return _out(np.where(_far(q, w), 10.0 * _log10(w) + 30.0, 10.0 * _log10(q)))


def dbm_to_w(dbm: ArrayLike) -> NDArray[np.float64] | float:
    """Power in dBm to watts."""
    d = np.asarray(dbm, dtype=np.float64)
    with np.errstate(over="ignore"):
        p = 1e-3 * np.power(10.0, d / 10.0)
        # past the doubles, one power of the shifted exponent (ADR 0998)
        return _out(np.where(_far(p, d), np.power(10.0, (d - 30.0) / 10.0), p))


def vrms_to_dbm(
    vrms: ArrayLike, impedance: float = DEFAULT_IMPEDANCE
) -> NDArray[np.float64] | float:
    """RMS voltage across ``impedance`` ohms to dBm (``P = Vrms**2 / R``)."""
    r = positive(impedance, "impedance")
    v = _non_negative(vrms, "RMS voltage")
    with np.errstate(over="ignore", under="ignore"):
        q = v * v / r / 1e-3
    # past the doubles, the sum of the logs (ADR 0998)
    far = 20.0 * _log10(v) - 10.0 * math.log10(r) + 30.0
    return _out(np.where(_far(q, v), far, 10.0 * _log10(q)))


def dbm_to_vrms(
    dbm: ArrayLike, impedance: float = DEFAULT_IMPEDANCE
) -> NDArray[np.float64] | float:
    """Power in dBm to RMS voltage across ``impedance`` ohms."""
    r = positive(impedance, "impedance")
    d = np.asarray(dbm, dtype=np.float64)
    with np.errstate(over="ignore", under="ignore"):
        pr = 1e-3 * np.power(10.0, d / 10.0) * r
        # past the doubles, sqrt(1e-3 R) t t with t = 10^(dBm/40): neither product leaves the
        # doubles unless the result does (ADR 0998)
        t = np.power(10.0, d / 40.0)
        far = math.sqrt(r) * math.sqrt(1e-3) * t * t
        return _out(np.where(_far(pr, d), far, np.sqrt(pr)))


def _mel_scale(scale: str) -> str:
    if scale not in ("htk", "slaney"):
        raise ValueError('scale must be "htk" or "slaney"')
    return scale


def _finite_non_negative(x: ArrayLike, what: str) -> NDArray[np.float64]:
    a = np.asarray(x, dtype=np.float64)
    if not np.all(np.isfinite(a)) or np.any(a < 0):
        raise ValueError(f"{what} must be finite and non-negative")
    return a


_SLANEY_HZ_PER_MEL = 200.0 / 3.0
_SLANEY_LOG_STEP = math.log(6.4) / 27.0


def hz_to_mel(hz: ArrayLike, *, scale: str = "htk") -> NDArray[np.float64] | float:
    """Frequency in Hz to mel: HTK ``2595*log10(1 + f/700)``, or Slaney, linear below 1 kHz and
    logarithmic above (conventions: Mel scale; ADR 0154)."""
    kind = _mel_scale(scale)
    f = _finite_non_negative(hz, "hz")
    if kind == "htk":  # log1p, so a tiny f keeps its digits (ADR 0831)
        return _out(_tiny_first(f, lambda a: 2595.0 * np.log1p(a / 700.0) / math.log(10)))
    linear = f / _SLANEY_HZ_PER_MEL
    with np.errstate(divide="ignore"):
        logarithmic = 15.0 + np.log(f / 1000.0) / _SLANEY_LOG_STEP
    return _out(np.where(f >= 1000.0, logarithmic, linear))


def mel_to_hz(mel: ArrayLike, *, scale: str = "htk") -> NDArray[np.float64] | float:
    """Mel to frequency in Hz, the inverse of ``hz_to_mel`` (conventions: Mel scale; ADR 0154)."""
    kind = _mel_scale(scale)
    m = _finite_non_negative(mel, "mel")
    if kind == "htk":  # expm1, so a tiny m keeps its digits (ADR 0831)
        with np.errstate(over="ignore"):  # a frequency past the doubles is inf
            return _out(_tiny_first(m, lambda a: 700.0 * np.expm1(a * math.log(10) / 2595.0)))
    linear = m * _SLANEY_HZ_PER_MEL
    logarithmic = 1000.0 * np.exp((m - 15.0) * _SLANEY_LOG_STEP)
    return _out(np.where(m >= 15.0, logarithmic, linear))


def hz_to_erb_rate(hz: ArrayLike) -> NDArray[np.float64] | float:
    """Frequency in Hz to ERB number, ``21.4*log10(4.37 f/1000 + 1)`` (conventions: ERB scale;
    ADR 0160)."""
    f = _finite_non_negative(hz, "hz")
    return _out(_tiny_first(f, lambda a: 21.4 * np.log1p(_erb_x(a)) / math.log(10)))


def erb_rate_to_hz(erb: ArrayLike) -> NDArray[np.float64] | float:
    """ERB number to frequency in Hz, the inverse of ``hz_to_erb_rate`` (conventions: ERB scale;
    ADR 0160)."""
    e = _finite_non_negative(erb, "erb")
    # expm1, so a tiny e keeps its digits; a value past 2^1000 over 2^4 before the 1000, exactly,
    # so the product cannot pass the doubles before the 1/4.37 (ADR 0831)

    def hz(a: NDArray[np.float64]) -> NDArray[np.float64]:
        p = np.expm1(a * math.log(10) / 21.4)
        s = np.where(p > 2.0**1000, 4, 0)
        return np.asarray(np.ldexp(np.ldexp(p, -s) * 1000.0 / 4.37, s), dtype=np.float64)

    with np.errstate(over="ignore"):  # a frequency past the doubles is inf
        return _out(_tiny_first(e, hz))


def _tiny_first(
    x: NDArray[np.float64], fn: Callable[[NDArray[np.float64]], NDArray[np.float64]]
) -> NDArray[np.float64]:
    """``fn(x)``, with an ``x`` below ``2^-1000`` scaled up by ``2^600`` first and the result
    scaled back: ``fn`` is linear there to a part in ``2^400``, and the scaling is exact up to the
    one rounding of a subnormal result, so the digits ``x/700`` and the like would lose among the
    subnormals are kept; bit for bit the same from ``2^-1000`` (ADR 0999)."""
    k = np.where(x < 2.0**-1000, 600, 0)
    return np.asarray(np.ldexp(fn(np.ldexp(x, k)), -k), dtype=np.float64)


def erb_bandwidth(hz: ArrayLike) -> NDArray[np.float64] | float:
    """The auditory filter's equivalent rectangular bandwidth in Hz, ``24.7 (4.37 f/1000 + 1)``
    (conventions: ERB scale; ADR 0160)."""
    f = _finite_non_negative(hz, "hz")
    return _out(24.7 * (_erb_x(f) + 1.0))


def _erb_x(f: NDArray[np.float64]) -> NDArray[np.float64]:
    """``4.37 f / 1000``, with ``f`` past ``2^1000`` over ``2^4`` first and the result scaled back,
    exactly, so ``4.37 f`` cannot pass the doubles; bit for bit the same below (ADR 0831)."""
    s = np.where(f > 2.0**1000, 4, 0)
    return np.asarray(np.ldexp(4.37 * np.ldexp(f, -s) / 1000.0, s), dtype=np.float64)


def erb_space(
    min_frequency: float, max_frequency: float, n_frequencies: int
) -> NDArray[np.float64]:
    """Frequencies equally spaced in ERB rate from ``min_frequency`` to ``max_frequency``, both
    included, ascending (conventions: ERB-spaced frequencies; ADR 0162)."""
    # each in full, min before max, as C# does (ADR 1001); real refuses NaN and the infinities
    lo = real(min_frequency, "min_frequency")
    if lo < 0:
        raise ValueError("min_frequency must be finite and at least 0")
    hi = real(max_frequency, "max_frequency")
    if not hi > lo:
        raise ValueError("max_frequency must be finite and above min_frequency")
    n = count(n_frequencies, "n_frequencies")
    if n < 1:
        raise ValueError("n_frequencies must be at least 1")
    if n == 1:
        return np.array([lo])
    e_lo, e_hi = float(hz_to_erb_rate(lo)), float(hz_to_erb_rate(hi))
    rates = np.array([e_lo + (e_hi - e_lo) * i / (n - 1) for i in range(n)])
    out = np.asarray(erb_rate_to_hz(rates), dtype=np.float64)
    out[0], out[-1] = lo, hi
    # the round trip through the rate is not exact: each point at most max and at least the one
    # before, so the points never descend nor leave [min, max] (ADR 1000)
    return np.maximum.accumulate(np.minimum(out, hi))


_BARK_AT_ZERO = -0.53 + 0.15 * (2.0 - -0.53)


def hz_to_bark(hz: ArrayLike) -> NDArray[np.float64] | float:
    """Frequency in Hz to Bark, Traunmüller (1990) with both corrections (conventions: Bark
    scale; ADR 0163)."""
    f = _finite_non_negative(hz, "hz")
    # 26.81 f passes the doubles above about 6.7e306: there 26.81/(1960/f + 1), exact (ADR 0842)
    big = f > 1e300
    small = np.where(big, 0.0, f)
    z = np.where(
        big, 26.81 / (1960.0 / np.where(big, f, 1.0) + 1.0), 26.81 * small / (1960.0 + small)
    )
    z = z - 0.53
    return _out(
        np.where(z < 2.0, z + 0.15 * (2.0 - z), np.where(z > 20.1, z + 0.22 * (z - 20.1), z))
    )


def bark_to_hz(bark: ArrayLike) -> NDArray[np.float64] | float:
    """Bark to frequency in Hz, the inverse of ``hz_to_bark`` (conventions: Bark scale;
    ADR 0163)."""
    b = np.asarray(bark, dtype=np.float64)
    if not (np.all(np.isfinite(b)) and np.all(b >= _BARK_AT_ZERO)):
        raise ValueError("bark must be finite and at least hz_to_bark(0)")
    z = np.where(b < 2.0, (b - 0.3) / 0.85, np.where(b > 20.1, (b + 4.422) / 1.22, b))
    if not np.all(z < 26.28):
        raise ValueError("bark must be below the limit 27.6396")
    return _out(np.maximum(0.0, 1960.0 * (z + 0.53) / (26.28 - z)))


WEIGHTING_POLES = (20.598997, 107.65265, 737.86223, 12194.217)
"""The IEC 61672-1 pole frequencies f1 to f4 in Hz (conventions: Frequency weightings)."""
_F1, _F2, _F3, _F4 = WEIGHTING_POLES


def _a_raw(f: NDArray[np.float64]) -> NDArray[np.float64]:
    return (
        40.0 * math.log10(_F4)
        + 80.0 * _log10(f)
        - 40.0 * np.log10(np.hypot(f, _F1))
        - 20.0 * np.log10(np.hypot(f, _F2))
        - 20.0 * np.log10(np.hypot(f, _F3))
        - 40.0 * np.log10(np.hypot(f, _F4))
    )


def _c_raw(f: NDArray[np.float64]) -> NDArray[np.float64]:
    return (
        40.0 * math.log10(_F4)
        + 40.0 * _log10(f)
        - 40.0 * np.log10(np.hypot(f, _F1))
        - 40.0 * np.log10(np.hypot(f, _F4))
    )


_A1000 = float(_a_raw(np.asarray(1000.0)))
_C1000 = float(_c_raw(np.asarray(1000.0)))


def a_weighting(frequency: ArrayLike) -> NDArray[np.float64] | float:
    """The IEC 61672-1 A-weighting in dB, 0 at 1 kHz (conventions: Frequency weightings;
    ADR 0164)."""
    return _out(_a_raw(_finite_non_negative(frequency, "frequency")) - _A1000)


def c_weighting(frequency: ArrayLike) -> NDArray[np.float64] | float:
    """The IEC 61672-1 C-weighting in dB, 0 at 1 kHz (conventions: Frequency weightings;
    ADR 0164)."""
    return _out(_c_raw(_finite_non_negative(frequency, "frequency")) - _C1000)


def _log_kilo(f: float) -> float:  # log10(f / 1000), and below 2^-1012 log10 f - 3 (ADR 0894)
    return math.log10(f / 1000) if f >= 2.0**-1012 else math.log10(f) - 3


def octave_bands(fraction: int, min_frequency: float, max_frequency: float) -> NDArray[np.float64]:
    """IEC 61260-1 base-10 fractional-octave bands with mid-band frequencies in
    ``[min_frequency, max_frequency]``, as rows ``[lower, center, upper]`` (conventions:
    Fractional-octave bands; ADR 0167)."""
    b = count(fraction, "fraction")
    if b < 1:
        raise ValueError("fraction must be at least 1")
    # each in full, min before max, as C# does (ADR 1001); real refuses NaN and the infinities
    lo = real(min_frequency, "min_frequency")
    if not lo > 0:
        raise ValueError("min_frequency must be finite and positive")
    hi = real(max_frequency, "max_frequency")
    if not hi >= lo:
        raise ValueError("max_frequency must be finite and at least min_frequency")
    shift = 0.5 if b % 2 == 0 else 0.0
    # below 2^-1012, log10 f - 3 and one power of 10: f / 1000 and a subnormal power of 10 lose
    # the low frequencies (ADR 0894)
    first = math.floor(b * 10 / 3 * _log_kilo(lo) - shift) - 1
    last = math.ceil(b * 10 / 3 * _log_kilo(hi) - shift) + 1
    rows = []
    for x in range(first, last + 1):
        e = 3 * (x + shift) / (10 * b)
        center = 1000 * 10**e if e > -300 else 10 ** (3 + e)
        if lo <= center <= hi:
            half = 10 ** (3 / (20 * b))
            rows.append([center / half, center, center * half])
    return np.array(rows, dtype=np.float64).reshape(len(rows), 3)
