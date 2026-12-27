"""Error-rate metrics."""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike, NDArray

from ._checks import bit_values, count, extended_real, sample_values


@dataclass(frozen=True)
class ErrorCount:
    """Errors over a compared span. ``rate`` is ``errors / compared``, NaN if nothing compared."""

    errors: int
    compared: int
    rate: float


def bit_errors(reference: ArrayLike, received: ArrayLike) -> ErrorCount:
    """Count differing bits between two equal-length bit sequences of 0s and 1s."""
    a = np.asarray(reference)
    b = np.asarray(received)
    if a.ndim != 1 or b.ndim != 1:
        raise ValueError("bit sequences must be one-dimensional")
    if a.shape != b.shape:
        raise ValueError(f"length mismatch: {a.shape[0]} reference vs {b.shape[0]} received")
    a = bit_values(a, "reference bits")
    b = bit_values(b, "received bits")
    errors = int(np.count_nonzero(a != b))
    n = int(a.shape[0])
    return ErrorCount(errors, n, errors / n if n else float("nan"))


@dataclass(frozen=True)
class Evm:
    """Error vector magnitude, normalized to the mean power of the reference symbols."""

    rms: float
    rms_percent: float
    rms_db: float
    peak: float
    peak_index: int
    num_symbols: int


def evm(measured: ArrayLike, reference: ArrayLike) -> Evm:
    """RMS and peak EVM of measured symbols against reference symbols; see docs/conventions.md."""
    m = sample_values(np.asarray(measured), "measured").astype(np.complex128)
    r = sample_values(np.asarray(reference), "reference").astype(np.complex128)
    if m.ndim != 1 or m.shape != r.shape or m.size == 0:
        raise ValueError("measured and reference must be non-empty 1-D arrays of the same length")
    if not (np.all(np.isfinite(m)) and np.all(np.isfinite(r))):
        raise ValueError("symbols must be finite")
    # the error and the reference each at their own power of 2, exactly, so that neither set of
    # squares leaves the doubles unless the EVM does (ADR 0634, ADR 0994)
    top = max(float(np.max(np.abs(p))) for p in (m.real, m.imag, r.real, r.imag))
    half = top >= 2.0**1023  # m - r could overflow; halved it cannot, and the halving is exact
    e = m * 0.5 - r * 0.5 if half else m - r
    se, ke, es = _scaled_power(e)
    sr, kr, _ = _scaled_power(r)
    if not sr > 0:
        raise ValueError("reference power must be positive")
    if not se > 0:
        return Evm(0.0, 0.0, -math.inf, 0.0, 0, int(m.size))
    shift = kr - ke + int(half)  # |e|/|r| = sqrt(se/sr) 2^shift
    q = math.sqrt(se / sr)
    rms = _ldexp(q, shift)
    a = np.abs(es)
    k = int(np.argmax(a))
    return Evm(
        rms=rms,
        rms_percent=100 * rms,
        rms_db=10 * math.log10(se / sr) + shift * _DB_PER_OCTAVE,
        peak=_ldexp(float(a[k]) / math.sqrt(sr / m.size), shift),
        peak_index=k,
        num_symbols=int(m.size),
    )


_DB_PER_OCTAVE = 20 * math.log10(2)


def _scaled_power(z: NDArray[np.complex128]) -> tuple[float, int, NDArray[np.complex128]]:
    """z at the power of 2 2^k that brings its largest part into [1, 2), its power there, and k."""
    top = max(float(np.max(np.abs(z.real))), float(np.max(np.abs(z.imag))))
    if top == 0:
        return 0.0, 0, z
    k = -(math.frexp(top)[1] - 1)
    zs = np.empty_like(z)
    zs.real, zs.imag = np.ldexp(z.real, k), np.ldexp(z.imag, k)
    return float(np.sum(zs.real * zs.real + zs.imag * zs.imag)), k, zs


def _ldexp(x: float, k: int) -> float:
    try:
        return math.ldexp(x, k)
    except OverflowError:  # past the doubles; C#'s ScaleB gives infinity
        return math.inf


def _eb_n0(eb_n0_db: float) -> float:
    eb_n0_db = extended_real(eb_n0_db, "eb_n0_db")  # in double, as C# converts (ADR 0996)
    try:
        return float(10 ** (eb_n0_db / 10))
    except OverflowError:  # above about 3080 dB; C# gets infinity here
        return math.inf


def qpsk_ber_theory(eb_n0_db: float) -> float:
    """Bit error rate of Gray-coded QPSK in AWGN: ``0.5 * erfc(sqrt(Eb/N0))``."""
    return 0.5 * math.erfc(math.sqrt(_eb_n0(eb_n0_db)))


def dbpsk_ber_theory(eb_n0_db: float) -> float:
    """Bit error rate of DBPSK in AWGN with differential detection: ``0.5 * exp(-Eb/N0)``
    (conventions: DBPSK BER theory; ADR 0771)."""
    return 0.5 * math.exp(-_eb_n0(eb_n0_db))


def dqpsk_ber_theory(eb_n0_db: float) -> float:
    """Bit error rate of Gray DQPSK (and pi/4-DQPSK) in AWGN with differential detection, by the
    trapezoid rule on Simon and Divsalar's integral (conventions: DQPSK BER theory; ADR 0773)."""
    g = _eb_n0(eb_n0_db)  # infinite: every exponential is 0
    s = np.sin(2 * math.pi / _TAIL_PANELS * np.arange(_TAIL_PANELS))
    r = math.sqrt(2)
    # from about 3077 dB g (2 + sqrt2 sin) is inf, and its term exp(-inf) = 0, as in C# (ADR 1003)
    with np.errstate(over="ignore"):
        terms = np.exp(-g * (2 + r * s))
    return float(np.sum(terms / (r + s))) / (2 * _TAIL_PANELS)


def msk_ber_theory(eb_n0_db: float) -> float:
    """Bit error rate of MSK in AWGN with coherent detection and differential decoding:
    ``2*p*(1 - p)``, ``p = 0.5*erfc(sqrt(Eb/N0))`` (conventions: MSK BER theory; ADR 0780)."""
    p = 0.5 * math.erfc(math.sqrt(_eb_n0(eb_n0_db)))
    return 2 * p * (1 - p)


def qpsk_ber_rayleigh_theory(eb_n0_db: float) -> float:
    """Bit error rate of Gray QPSK in Rayleigh fading with a coherent receiver, mean Eb/N0 in dB:
    ``0.5 * (1 - sqrt(g / (1 + g)))`` (conventions: EVM and BER)."""
    g = _eb_n0(eb_n0_db)
    if math.isinf(g):  # past the doubles 1/(4 g), to a part in 1e300 (ADR 0995)
        return 0.25 * 10 ** (-float(eb_n0_db) / 10)
    # divided in turn: the product of the two factors overflows past about 9e307 (ADR 0995)
    return 0.5 / (1 + g) / (1 + math.sqrt(g / (1 + g)))


def qam16_ber_theory(eb_n0_db: float) -> float:
    """Exact bit error rate of Gray 16-QAM in AWGN (conventions: EVM and BER)."""
    r = math.sqrt(2 * _eb_n0(eb_n0_db) / 5)
    return (3 * math.erfc(r) + 2 * math.erfc(3 * r) - math.erfc(5 * r)) / 8


def qam16_ser_theory(eb_n0_db: float) -> float:
    """Exact symbol error rate of 16-QAM in AWGN: ``p*(2 - p)``, ``p = 0.75*erfc(r)``."""
    p = 0.75 * math.erfc(math.sqrt(2 * _eb_n0(eb_n0_db) / 5))
    return p * (2 - p)


def qam64_ber_theory(eb_n0_db: float) -> float:
    """Exact bit error rate of Gray 64-QAM in AWGN (conventions: EVM and BER; ADR 0052)."""
    r = math.sqrt(_eb_n0(eb_n0_db) / 7)
    e = math.erfc
    return (7 * e(r) + 6 * e(3 * r) - e(5 * r) + e(9 * r) - e(13 * r)) / 24


def qam64_ser_theory(eb_n0_db: float) -> float:
    """Exact symbol error rate of 64-QAM in AWGN: ``p*(2 - p)``, ``p = 0.875*erfc(r)``."""
    p = 0.875 * math.erfc(math.sqrt(_eb_n0(eb_n0_db) / 7))
    return p * (2 - p)


_QAM256_BER_TERMS = (
    (15, 1),
    (14, 3),
    (-1, 5),
    (5, 9),
    (4, 11),
    (-5, 13),
    (-4, 15),
    (5, 17),
    (4, 19),
    (-3, 21),
    (-2, 23),
    (1, 25),
    (-1, 29),
)  # (coefficient, multiple of r)


def qam256_ber_theory(eb_n0_db: float) -> float:
    """Exact bit error rate of Gray 256-QAM in AWGN (conventions: EVM and BER; ADR 0777)."""
    r = math.sqrt(4 * _eb_n0(eb_n0_db) / 85)
    return sum(c * math.erfc(m * r) for c, m in _QAM256_BER_TERMS) / 64


def qam256_ser_theory(eb_n0_db: float) -> float:
    """Exact symbol error rate of 256-QAM in AWGN: ``p*(2 - p)``, ``p = (15/16)*erfc(r)``."""
    p = 0.9375 * math.erfc(math.sqrt(4 * _eb_n0(eb_n0_db) / 85))
    return p * (2 - p)


def fsk_ser_theory(eb_n0_db: float, order: int = 2) -> float:
    """Symbol error rate of noncoherent orthogonal M-FSK in AWGN (conventions: EVM and BER;
    ADR 0054)."""
    if count(order, "order") not in (2, 4, 8, 16):
        raise ValueError("order must be 2, 4, 8 or 16")
    g = int(order).bit_length() - 1
    es = g * _eb_n0(eb_n0_db)
    total = 0.0
    c = 1.0
    for k in range(1, int(order)):
        c = c * (int(order) - k) / k
        term = c / (k + 1) * math.exp(-k * es / (k + 1))
        total = total + term if k % 2 else total - term
    return total


def fsk_ber_theory(eb_n0_db: float, order: int = 2) -> float:
    """Bit error rate of noncoherent orthogonal M-FSK in AWGN: ``Ps*(M/2)/(M - 1)``."""
    ps = fsk_ser_theory(eb_n0_db, order)
    return ps * (int(order) / 2) / (int(order) - 1)


_TAIL_PANELS = 4096
_SMALL_TAIL = 0.01


def _phase_tail(psi: float, es_n0: float) -> float:
    """P(received phase beyond psi on one side), Pawula's integral by Simpson's rule."""
    k = es_n0 * math.sin(psi) ** 2
    if k == 0:
        return (math.pi - psi) / (2 * math.pi)
    if math.isinf(k):
        return 0.0
    if k < _SMALL_TAIL:  # the boundary layer at theta = 0 is finer than the panels: t = cot(theta)
        c = math.cos(psi) / math.sin(psi)
        h = abs(c) / _TAIL_PANELS
        t = h * np.arange(_TAIL_PANELS + 1)
        weights = np.where(np.arange(_TAIL_PANELS + 1) % 2 == 1, 4.0, 2.0)
        weights[0] = weights[-1] = 1.0
        part = float(np.dot(weights, np.exp(-k * t * t) / (1 + t * t))) * h / 3
        return math.erfc(math.sqrt(k)) / 4 + math.copysign(part, c) * math.exp(-k) / (2 * math.pi)
    h = (math.pi - psi) / _TAIL_PANELS
    theta = h * np.arange(1, _TAIL_PANELS)
    # past the doubles k/sin^2 is inf, and its term exp(-inf) = 0, as in C# (ADR 0997)
    with np.errstate(over="ignore"):
        inner = np.exp(-k / np.sin(theta) ** 2)
    weights = np.where(np.arange(1, _TAIL_PANELS) % 2 == 1, 4.0, 2.0)
    total = float(np.dot(weights, inner)) + math.exp(-es_n0)  # the theta = 0 end is 0
    return total * h / 3 / (2 * math.pi)


def _differential_tail(psi: float, es_n0: float) -> float:
    """P(differential phase beyond psi on one side), Pawula's integral by Simpson's rule."""
    if es_n0 == 0:
        return (math.pi - psi) / (2 * math.pi)
    c = math.cos(psi)
    h = math.pi / _TAIL_PANELS
    d = 1 - c * np.cos(h * np.arange(_TAIL_PANELS + 1) - math.pi / 2)
    weights = np.where(np.arange(_TAIL_PANELS + 1) % 2 == 1, 4.0, 2.0)
    weights[0] = weights[-1] = 1.0
    return float(np.dot(weights, np.exp(-es_n0 * d) / d)) * h / 3 * math.sin(psi) / (4 * math.pi)


def d8psk_ser_theory(eb_n0_db: float) -> float:
    """Symbol error rate of D8PSK with the differential detector in AWGN: ``2*F(pi/8)``
    (conventions: D8PSK error rates; ADR 0778)."""
    return 2 * _differential_tail(math.pi / 8, 3 * _eb_n0(eb_n0_db))


def d8psk_ber_theory(eb_n0_db: float) -> float:
    """Bit error rate of Gray D8PSK with the differential detector in AWGN:
    ``(2/3)*(F(pi/8) + F(3*pi/8))`` (conventions: D8PSK error rates; ADR 0778)."""
    es_n0 = 3 * _eb_n0(eb_n0_db)
    tail = _differential_tail(math.pi / 8, es_n0) + _differential_tail(3 * math.pi / 8, es_n0)
    return 2 / 3 * tail


def psk8_ser_theory(eb_n0_db: float) -> float:
    """Exact symbol error rate of 8-PSK in AWGN: ``2*T(pi/8)`` (conventions: EVM and BER)."""
    return 2 * _phase_tail(math.pi / 8, 3 * _eb_n0(eb_n0_db))


def psk8_ber_theory(eb_n0_db: float) -> float:
    """Exact bit error rate of Gray 8-PSK in AWGN: ``(2/3)*(T(pi/8) + T(3*pi/8))``."""
    es_n0 = 3 * _eb_n0(eb_n0_db)
    return 2 / 3 * (_phase_tail(math.pi / 8, es_n0) + _phase_tail(3 * math.pi / 8, es_n0))


def psk16_ser_theory(eb_n0_db: float) -> float:
    """Exact symbol error rate of 16-PSK in AWGN: ``2*T(pi/16)`` with ``Es = 4*Eb``
    (conventions: EVM and BER; ADR 0783)."""
    return 2 * _phase_tail(math.pi / 16, 4 * _eb_n0(eb_n0_db))


def psk16_ber_theory(eb_n0_db: float) -> float:
    """Exact bit error rate of Gray 16-PSK in AWGN:
    ``T1/2 + T3/2 + (T9 + T11 - T13 - T15)/4`` with ``Tj = T(j*pi/16)`` (conventions: EVM and BER;
    ADR 0783)."""
    es_n0 = 4 * _eb_n0(eb_n0_db)
    t = {j: _phase_tail(j * math.pi / 16, es_n0) for j in (1, 3, 9, 11, 13, 15)}
    return (t[1] + t[3]) / 2 + (t[9] + t[11] - t[13] - t[15]) / 4
