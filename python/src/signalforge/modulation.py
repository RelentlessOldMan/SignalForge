"""Symbol mapping, FSK, OFDM and analog modulation. Definitions in docs/conventions.md."""

from __future__ import annotations

import math
from collections.abc import Callable
from typing import Any

import numpy as np
from numpy.typing import ArrayLike, NDArray

from ._checks import bit_values, count, real, reals, sample_values
from .dsp import FirFilter, LeftRight
from .spectral import analytic_signal

_INV_SQRT2 = 1.0 / np.sqrt(2.0)
_INV_SQRT10 = 1.0 / math.sqrt(10.0)
_QAM16_THRESHOLD = 2.0 / math.sqrt(10.0)
_INV_SQRT5 = 1.0 / math.sqrt(5.0)
_PAM4_THRESHOLD = 2.0 / math.sqrt(5.0)
_INV_SQRT21 = 1.0 / math.sqrt(21.0)
_PAM8_T2 = 2.0 / math.sqrt(21.0)
_PAM8_T4 = 4.0 / math.sqrt(21.0)
_PAM8_T6 = 6.0 / math.sqrt(21.0)
_INV_SQRT42 = 1.0 / math.sqrt(42.0)
_INV_SQRT170 = 1.0 / math.sqrt(170.0)
_QAM256_T = [k / math.sqrt(170.0) for k in range(15)]  # index k holds k/sqrt(170)
_QAM64_T2 = 2.0 / math.sqrt(42.0)
_QAM64_T4 = 4.0 / math.sqrt(42.0)
_QAM64_T6 = 6.0 / math.sqrt(42.0)


def _bits(bits: ArrayLike) -> NDArray[np.uint8]:
    b = np.asarray(bits)
    if b.ndim != 1:
        raise ValueError("bits must be one-dimensional")
    return bit_values(b, "bits")


def bpsk_map(bits: ArrayLike) -> NDArray[np.complex128]:
    """BPSK: bit ``b`` to ``1 - 2*b``, imaginary part +0 (conventions: Bits and symbols;
    ADR 0769)."""
    b = _bits(bits)
    symbols = ((1.0 - 2.0 * b) + 0j).astype(np.complex128)
    return symbols


def bpsk_demap_hard(symbols: ArrayLike) -> NDArray[np.uint8]:
    """Hard-decision BPSK: bit 1 where I is negative; 0 of either sign gives bit 0, Q is ignored
    and a NaN refused (conventions: Bits and symbols; ADR 0769)."""
    s = sample_values(np.asarray(symbols), "symbols").astype(np.complex128)
    if s.ndim != 1:
        raise ValueError("symbols must be one-dimensional")
    if np.isnan(s).any():
        raise ValueError("symbols must not be NaN")
    out: NDArray[np.uint8] = (s.real < 0).astype(np.uint8)
    return out


def pam4_map(bits: ArrayLike) -> NDArray[np.complex128]:
    """Gray-coded 4-PAM: ``(b0, b1)`` to ``(1 - 2*b0)*(3 - 2*b1)/sqrt(5)``, imaginary part +0
    (conventions: Bits and symbols; ADR 0775)."""
    g = _groups(bits, 2, "4-PAM").astype(np.float64)
    level = (1 - 2 * g[:, 0]) * (3 - 2 * g[:, 1])
    symbols = ((level * _INV_SQRT5) + 0j).astype(np.complex128)
    return symbols


def pam4_demap_hard(symbols: ArrayLike) -> NDArray[np.uint8]:
    """Hard-decision 4-PAM on ``v = Re y``: first bit ``v < 0``, second ``|v| < 2/sqrt(5)``; Q is
    ignored and a NaN refused (conventions: Bits and symbols; ADR 0775)."""
    s = sample_values(np.asarray(symbols), "symbols").astype(np.complex128)
    if s.ndim != 1:
        raise ValueError("symbols must be one-dimensional")
    if np.isnan(s).any():
        raise ValueError("symbols must not be NaN")
    out = np.empty(2 * s.size, dtype=np.uint8)
    out[0::2] = s.real < 0
    out[1::2] = np.abs(s.real) < _PAM4_THRESHOLD
    return out


def pam8_map(bits: ArrayLike) -> NDArray[np.complex128]:
    """Gray-coded 8-PAM: ``(a, b, c)`` to ``(1 - 2*a)*(4 + (1 - 2*b)*(3 - 2*c))/sqrt(21)``,
    imaginary part +0 (conventions: Bits and symbols; ADR 0779)."""
    g = _groups(bits, 3, "8-PAM").astype(np.float64)
    level = (1 - 2 * g[:, 0]) * (4 + (1 - 2 * g[:, 1]) * (3 - 2 * g[:, 2]))
    symbols = ((level * _INV_SQRT21) + 0j).astype(np.complex128)
    return symbols


def pam8_demap_hard(symbols: ArrayLike) -> NDArray[np.uint8]:
    """Hard-decision 8-PAM on ``v = Re y`` with ``a = |v|``: bits ``v < 0``, ``a < 4/sqrt(21)``
    and ``2/sqrt(21) < a < 6/sqrt(21)``; Q is ignored and a NaN refused (conventions: Bits and
    symbols; ADR 0779)."""
    s = sample_values(np.asarray(symbols), "symbols").astype(np.complex128)
    if s.ndim != 1:
        raise ValueError("symbols must be one-dimensional")
    if np.isnan(s).any():
        raise ValueError("symbols must not be NaN")
    v = s.real
    a = np.abs(v)
    out = np.empty(3 * s.size, dtype=np.uint8)
    out[0::3] = v < 0
    out[1::3] = a < _PAM8_T4
    out[2::3] = (a > _PAM8_T2) & (a < _PAM8_T6)
    return out


def qpsk_map(bits: ArrayLike) -> NDArray[np.complex128]:
    """Gray-coded QPSK: bit pair ``(b0, b1)`` to ``((1-2*b0) + j*(1-2*b1)) / sqrt(2)``."""
    b = _bits(bits)
    if b.size % 2:
        raise ValueError("QPSK needs an even number of bits")
    i = 1.0 - 2.0 * b[0::2]
    q = 1.0 - 2.0 * b[1::2]
    symbols: NDArray[np.complex128] = (i + 1j * q) * _INV_SQRT2
    return symbols


def qpsk_demap_hard(symbols: ArrayLike) -> NDArray[np.uint8]:
    """Hard-decision QPSK demapping: bit is 1 where I (or Q) is negative; exactly 0 gives bit 0."""
    s = sample_values(np.asarray(symbols), "symbols").astype(np.complex128)
    if s.ndim != 1:
        raise ValueError("symbols must be one-dimensional")
    if np.isnan(s).any():
        raise ValueError("symbols must not be NaN")
    out = np.empty(2 * s.size, dtype=np.uint8)
    out[0::2] = s.real < 0
    out[1::2] = s.imag < 0
    return out


def _groups(bits: ArrayLike, k: int, name: str) -> NDArray[np.int64]:
    b = _bits(bits)
    if b.size % k:
        raise ValueError(f"{name} needs a multiple of {k} bits")
    groups = b.reshape(-1, k).astype(np.int64)
    return groups


def _bits_of(labels: NDArray[np.int64], k: int) -> NDArray[np.uint8]:
    shifts = np.arange(k - 1, -1, -1)
    return ((labels[:, None] >> shifts) & 1).astype(np.uint8).reshape(-1)


def psk8_map(bits: ArrayLike) -> NDArray[np.complex128]:
    """Gray-coded 8-PSK: label ``m`` (3 bits, MSB first) to ``exp(j*pi*p/4)`` where
    ``p ^ (p >> 1) == m`` (conventions: Bits and symbols)."""
    g = _groups(bits, 3, "8-PSK")
    m = 4 * g[:, 0] + 2 * g[:, 1] + g[:, 2]
    p = m ^ (m >> 1) ^ (m >> 2)
    symbols = np.asarray(np.exp(1j * (np.pi / 4) * p), dtype=np.complex128)
    return symbols


def psk8_demap_hard(symbols: ArrayLike) -> NDArray[np.uint8]:
    """Hard-decision 8-PSK: the nearest point's label; 0 decides ``000``."""
    s = sample_values(np.asarray(symbols), "symbols").astype(np.complex128)
    if s.ndim != 1:
        raise ValueError("symbols must be one-dimensional")
    if np.isnan(s).any():
        raise ValueError("symbols must not be NaN")
    p = np.mod(np.floor(np.arctan2(s.imag, s.real) / (np.pi / 4) + 0.5), 8).astype(np.int64)
    return _bits_of(p ^ (p >> 1), 3)


def psk16_map(bits: ArrayLike) -> NDArray[np.complex128]:
    """Gray-coded 16-PSK: label ``m`` (4 bits, MSB first) to ``exp(j*pi*p/8)`` where
    ``p ^ (p >> 1) == m`` (conventions: Bits and symbols, 16-PSK; ADR 0782)."""
    g = _groups(bits, 4, "16-PSK")
    m = 8 * g[:, 0] + 4 * g[:, 1] + 2 * g[:, 2] + g[:, 3]
    p = m ^ (m >> 1) ^ (m >> 2) ^ (m >> 3)
    symbols = np.asarray(np.exp(1j * (np.pi / 8) * p), dtype=np.complex128)
    return symbols


def psk16_demap_hard(symbols: ArrayLike) -> NDArray[np.uint8]:
    """Hard-decision 16-PSK: the nearest point's label; 0 decides ``0000`` (ADR 0782)."""
    s = sample_values(np.asarray(symbols), "symbols").astype(np.complex128)
    if s.ndim != 1:
        raise ValueError("symbols must be one-dimensional")
    if np.isnan(s).any():
        raise ValueError("symbols must not be NaN")
    p = np.mod(np.floor(np.arctan2(s.imag, s.real) / (np.pi / 8) + 0.5), 16).astype(np.int64)
    return _bits_of(p ^ (p >> 1), 4)


def qam16_map(bits: ArrayLike) -> NDArray[np.complex128]:
    """Gray-coded 16-QAM: ``I`` from ``(b0, b1)``, ``Q`` from ``(b2, b3)``, each
    ``(1 - 2*first)*(3 - 2*second)``, over ``sqrt(10)`` (conventions: Bits and symbols)."""
    g = _groups(bits, 4, "16-QAM").astype(np.float64)
    i = (1 - 2 * g[:, 0]) * (3 - 2 * g[:, 1])
    q = (1 - 2 * g[:, 2]) * (3 - 2 * g[:, 3])
    symbols = np.asarray((i + 1j * q) * _INV_SQRT10, dtype=np.complex128)
    return symbols


def qam16_demap_hard(symbols: ArrayLike) -> NDArray[np.uint8]:
    """Hard-decision 16-QAM: per component, first bit ``v < 0``, second ``|v| < 2/sqrt(10)``."""
    s = sample_values(np.asarray(symbols), "symbols").astype(np.complex128)
    if s.ndim != 1:
        raise ValueError("symbols must be one-dimensional")
    if np.isnan(s).any():
        raise ValueError("symbols must not be NaN")
    out = np.empty(4 * s.size, dtype=np.uint8)
    out[0::4] = s.real < 0
    out[1::4] = np.abs(s.real) < _QAM16_THRESHOLD
    out[2::4] = s.imag < 0
    out[3::4] = np.abs(s.imag) < _QAM16_THRESHOLD
    return out


def qam64_map(bits: ArrayLike) -> NDArray[np.complex128]:
    """Gray-coded 64-QAM: ``I`` from ``(b0, b1, b2)``, ``Q`` from ``(b3, b4, b5)``, each
    ``(1 - 2*a)*(4 + (1 - 2*b)*(3 - 2*c))``, over ``sqrt(42)`` (conventions: Bits and symbols)."""
    g = _groups(bits, 6, "64-QAM").astype(np.float64)
    i = (1 - 2 * g[:, 0]) * (4 + (1 - 2 * g[:, 1]) * (3 - 2 * g[:, 2]))
    q = (1 - 2 * g[:, 3]) * (4 + (1 - 2 * g[:, 4]) * (3 - 2 * g[:, 5]))
    return np.asarray((i + 1j * q) * _INV_SQRT42, dtype=np.complex128)


def qam64_demap_hard(symbols: ArrayLike) -> NDArray[np.uint8]:
    """Hard-decision 64-QAM: per component ``v`` with ``a = |v|``, bits ``v < 0``,
    ``a < 4/sqrt(42)`` and ``2/sqrt(42) < a < 6/sqrt(42)``."""
    s = sample_values(np.asarray(symbols), "symbols").astype(np.complex128)
    if s.ndim != 1:
        raise ValueError("symbols must be one-dimensional")
    if np.isnan(s).any():
        raise ValueError("symbols must not be NaN")
    out = np.empty(6 * s.size, dtype=np.uint8)
    for j, v in enumerate((s.real, s.imag)):
        a = np.abs(v)
        out[3 * j :: 6] = v < 0
        out[3 * j + 1 :: 6] = a < _QAM64_T4
        out[3 * j + 2 :: 6] = (a > _QAM64_T2) & (a < _QAM64_T6)
    return out


def _pam16(g: NDArray[np.float64], j: int) -> NDArray[np.float64]:
    a, b, c, d = g[:, j], g[:, j + 1], g[:, j + 2], g[:, j + 3]
    out: NDArray[np.float64] = (1 - 2 * a) * (8 + (1 - 2 * b) * (4 + (1 - 2 * c) * (3 - 2 * d)))
    return out


def qam256_map(bits: ArrayLike) -> NDArray[np.complex128]:
    """Gray-coded 256-QAM: ``I`` from ``(b0, b1, b2, b3)``, ``Q`` from ``(b4, b5, b6, b7)``, each
    ``(1 - 2*a)*(8 + (1 - 2*b)*(4 + (1 - 2*c)*(3 - 2*d)))``, over ``sqrt(170)`` (conventions:
    Bits and symbols; ADR 0776)."""
    g = _groups(bits, 8, "256-QAM").astype(np.float64)
    return np.asarray((_pam16(g, 0) + 1j * _pam16(g, 4)) * _INV_SQRT170, dtype=np.complex128)


def qam256_demap_hard(symbols: ArrayLike) -> NDArray[np.uint8]:
    """Hard-decision 256-QAM: per component ``v`` with ``a = |v|`` and ``Tk = k/sqrt(170)``,
    bits ``v < 0``, ``a < T8``, ``T4 < a < T12`` and ``T2 < a < T6`` or ``T10 < a < T14``
    (conventions: Bits and symbols; ADR 0776)."""
    s = sample_values(np.asarray(symbols), "symbols").astype(np.complex128)
    if s.ndim != 1:
        raise ValueError("symbols must be one-dimensional")
    if np.isnan(s).any():
        raise ValueError("symbols must not be NaN")
    t = _QAM256_T
    out = np.empty(8 * s.size, dtype=np.uint8)
    for j, v in enumerate((s.real, s.imag)):
        a = np.abs(v)
        out[4 * j :: 8] = v < 0
        out[4 * j + 1 :: 8] = a < t[8]
        out[4 * j + 2 :: 8] = (a > t[4]) & (a < t[12])
        out[4 * j + 3 :: 8] = ((a > t[2]) & (a < t[6])) | ((a > t[10]) & (a < t[14]))
    return out


def _label_bits(k: int) -> NDArray[np.uint8]:
    m = np.arange(1 << k)
    return ((m[:, None] >> np.arange(k - 1, -1, -1)) & 1).astype(np.uint8).reshape(-1)


def _demap_llr(
    symbols: ArrayLike, noise_variance: float, points: NDArray[np.complex128], k: int
) -> NDArray[np.float64]:
    nv = real(noise_variance, "noise_variance")  # before the symbols, as in C# (ADR 0985)
    if not nv > 0:
        raise ValueError("noise_variance must be positive and finite")
    s = sample_values(np.asarray(symbols), "symbols").astype(np.complex128)
    if s.ndim != 1:
        raise ValueError("symbols must be one-dimensional")
    if not np.isfinite(s).all():
        raise ValueError("symbols must be finite")
    # |y - p|^2 - |y - c|^2 = 2^(e+1) f_p for c the nearest point, with y = y' 2^e and
    # f_p = ((p + c) 2^(-e-1) - y') (p - c) by parts: no overflow, and no rounding of y against
    # the points (ADR 0636)
    top = np.maximum(np.abs(s.real), np.abs(s.imag))
    e = np.maximum(np.where(top > 0, np.frexp(top)[1] - 1, 0), -1000)
    yr, yi = np.ldexp(s.real, -e)[:, None], np.ldexp(s.imag, -e)[:, None]
    h = np.ldexp(1.0, -e - 1)[:, None]
    pr, pi = points.real[None, :], points.imag[None, :]
    c = np.argmin((pr * h - yr) * pr + (pi * h - yi) * pi, axis=1)
    cr, ci = points.real[c][:, None], points.imag[c][:, None]
    f = ((pr + cr) * h - yr) * (pr - cr) + ((pi + ci) * h - yi) * (pi - ci)
    j = math.frexp(nv)[1] - 1
    m = math.ldexp(nv, -j)
    labels = np.arange(points.size)
    out = np.empty((s.size, k))
    for i in range(k):
        one = ((labels >> (k - 1 - i)) & 1) == 1
        if s.size:
            with np.errstate(over="ignore"):  # an LLR past the largest double is ±inf, as in IEEE
                d = (f[:, one].min(axis=1) - f[:, ~one].min(axis=1)) / m
                out[:, i] = np.ldexp(d, e + 1 - j)
    return out.reshape(-1)


_BPSK_POINTS = bpsk_map(_label_bits(1))
_PAM4_POINTS = pam4_map(_label_bits(2))
_PAM8_POINTS = pam8_map(_label_bits(3))
_QPSK_POINTS = qpsk_map(_label_bits(2))
_PSK8_POINTS = psk8_map(_label_bits(3))
_PSK16_POINTS = psk16_map(_label_bits(4))
_QAM16_POINTS = qam16_map(_label_bits(4))
_QAM64_POINTS = qam64_map(_label_bits(6))
_QAM256_POINTS = qam256_map(_label_bits(8))


def bpsk_demap_llr(symbols: ArrayLike, noise_variance: float) -> NDArray[np.float64]:
    """Max-log LLRs of BPSK, exact and equal to ``4 Re(y)/N0``, positive for bit 0 (conventions:
    Bits and symbols, Soft demapping; ADR 0769)."""
    return _demap_llr(symbols, noise_variance, _BPSK_POINTS, 1)


def pam4_demap_llr(symbols: ArrayLike, noise_variance: float) -> NDArray[np.float64]:
    """Max-log LLRs of 4-PAM, positive for bit 0 (conventions: Bits and symbols, Soft demapping;
    ADR 0775)."""
    return _demap_llr(symbols, noise_variance, _PAM4_POINTS, 2)


def pam8_demap_llr(symbols: ArrayLike, noise_variance: float) -> NDArray[np.float64]:
    """Max-log LLRs of 8-PAM, positive for bit 0 (conventions: Bits and symbols, Soft demapping;
    ADR 0779)."""
    return _demap_llr(symbols, noise_variance, _PAM8_POINTS, 3)


def qpsk_demap_llr(symbols: ArrayLike, noise_variance: float) -> NDArray[np.float64]:
    """Max-log LLRs of QPSK, positive for bit 0 (conventions: Bits and symbols, Soft demapping)."""
    return _demap_llr(symbols, noise_variance, _QPSK_POINTS, 2)


def psk8_demap_llr(symbols: ArrayLike, noise_variance: float) -> NDArray[np.float64]:
    """Max-log LLRs of 8-PSK, positive for bit 0 (conventions: Bits and symbols, Soft demapping)."""
    return _demap_llr(symbols, noise_variance, _PSK8_POINTS, 3)


def psk16_demap_llr(symbols: ArrayLike, noise_variance: float) -> NDArray[np.float64]:
    """Max-log LLRs of 16-PSK, positive for bit 0 (conventions: Bits and symbols, Soft
    demapping; ADR 0782)."""
    return _demap_llr(symbols, noise_variance, _PSK16_POINTS, 4)


def qam16_demap_llr(symbols: ArrayLike, noise_variance: float) -> NDArray[np.float64]:
    """Max-log LLRs of 16-QAM, positive for bit 0 (conventions: Bits and symbols, Soft
    demapping)."""
    return _demap_llr(symbols, noise_variance, _QAM16_POINTS, 4)


def qam64_demap_llr(symbols: ArrayLike, noise_variance: float) -> NDArray[np.float64]:
    """Max-log LLRs of 64-QAM, positive for bit 0 (conventions: Bits and symbols, Soft
    demapping)."""
    return _demap_llr(symbols, noise_variance, _QAM64_POINTS, 6)


def qam256_demap_llr(symbols: ArrayLike, noise_variance: float) -> NDArray[np.float64]:
    """Max-log LLRs of 256-QAM, positive for bit 0 (conventions: Bits and symbols, Soft
    demapping; ADR 0776)."""
    return _demap_llr(symbols, noise_variance, _QAM256_POINTS, 8)


_FSK_ORDERS = {2: 1, 4: 2, 8: 3, 16: 4}


def _fsk_args(
    order: int, samples_per_symbol: int, modulation_index: float
) -> tuple[int, int, float]:
    if count(order, "order") not in _FSK_ORDERS:
        raise ValueError("order must be 2, 4, 8 or 16")
    sps = count(samples_per_symbol, "samples_per_symbol")
    if sps < 1:
        raise ValueError("samples_per_symbol must be at least 1")
    h = real(modulation_index, "modulation_index")
    if h <= 0:
        raise ValueError("modulation_index must be positive")
    return _FSK_ORDERS[int(order)], sps, h


def _phase_bound(h: float, bound: int) -> None:
    # the phase stays within (pi h) * bound; if that overflows the samples would be NaN (ADR 0865)
    if math.isinf(math.pi * h * bound):
        raise ValueError("modulation_index is too large: the phase overflows")


_QUARTER_TURNS = np.array([1, 1j, -1, complex(0, -1)], np.complex128)  # every zero part +0
_DQPSK_STEP = np.array([0, 1, 3, 2])  # the pair's value 2*b0 + b1 to its Gray step in quarter turns
_DQPSK_PAIR = np.array([[0, 0], [0, 1], [1, 1], [1, 0]], np.uint8)  # the step back to its pair


def dbpsk_modulate(bits: ArrayLike) -> NDArray[np.complex128]:
    """Differential BPSK: a reference 1, then each symbol the last times ``1 - 2*b``
    (conventions: Differential PSK; ADR 0770)."""
    b = _bits(bits).astype(np.int64)
    p = np.concatenate(([0], np.cumsum(2 * b) % 4))
    out: NDArray[np.complex128] = _QUARTER_TURNS[p]
    return out


def dqpsk_modulate(bits: ArrayLike) -> NDArray[np.complex128]:
    """Differential QPSK: a reference 1, then each symbol the last turned by the bit pair's Gray
    step of 0 to 3 quarter turns (conventions: Differential PSK; ADR 0770)."""
    g = _groups(bits, 2, "DQPSK")
    k = _DQPSK_STEP[2 * g[:, 0] + g[:, 1]]
    p = np.concatenate(([0], np.cumsum(k) % 4))
    out: NDArray[np.complex128] = _QUARTER_TURNS[p]
    return out


def _differential(symbols: ArrayLike) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    y = sample_values(np.asarray(symbols), "symbols").astype(np.complex128)
    if y.ndim != 1:
        raise ValueError("symbols must be one-dimensional")
    if y.size == 0:
        raise ValueError("symbols must not be empty")
    if not np.isfinite(y).all():
        raise ValueError("symbols must be finite")
    i, q = _unit_scaled(y)
    return i[1:] * i[:-1] + q[1:] * q[:-1], q[1:] * i[:-1] - i[1:] * q[:-1]


def dbpsk_demodulate(symbols: ArrayLike) -> NDArray[np.uint8]:
    """Differential BPSK detection: bit 1 where ``Re(y[n] conj(y[n-1])) < 0`` (conventions:
    Differential PSK; ADR 0770)."""
    re, _ = _differential(symbols)
    out: NDArray[np.uint8] = (re < 0).astype(np.uint8)
    return out


def dqpsk_demodulate(symbols: ArrayLike) -> NDArray[np.uint8]:
    """Differential QPSK detection: ``y[n] conj(y[n-1])`` to the nearest quarter turn, a tie to
    the lower step, then to its Gray pair (conventions: Differential PSK; ADR 0770)."""
    re, im = _differential(symbols)
    k = np.where(np.abs(re) >= np.abs(im), np.where(re >= 0, 0, 2), np.where(im > 0, 1, 3))
    out: NDArray[np.uint8] = _DQPSK_PAIR[k].reshape(-1)
    return out


_H = float(np.sqrt(0.5))
_EIGHTH_TURNS = np.array(
    [
        complex(1, 0),
        complex(_H, _H),
        complex(0, 1),
        complex(-_H, _H),
        complex(-1, 0),
        complex(-_H, -_H),
        complex(0, -1),
        complex(_H, -_H),
    ],
    np.complex128,
)  # every zero part +0
_PI4_STEP = np.array([1, 3, 7, 5])  # the pair's value 2*b0 + b1 to its step in eighth turns


def pi4_dqpsk_modulate(bits: ArrayLike) -> NDArray[np.complex128]:
    """pi/4-DQPSK: a reference 1, then each symbol the last turned by +pi/4, +3pi/4, -pi/4 or
    -3pi/4 for the pairs 00, 01, 10, 11 (conventions: Differential PSK; ADR 0772)."""
    g = _groups(bits, 2, "pi/4-DQPSK")
    k = _PI4_STEP[2 * g[:, 0] + g[:, 1]]
    p = np.concatenate(([0], np.cumsum(k) % 8))
    out: NDArray[np.complex128] = _EIGHTH_TURNS[p]
    return out


def pi4_dqpsk_demodulate(symbols: ArrayLike) -> NDArray[np.uint8]:
    """pi/4-DQPSK detection: from ``z = y[n] conj(y[n-1])``, the first bit 1 where ``Im z < 0``,
    the second where ``Re z < 0`` (conventions: Differential PSK; ADR 0772)."""
    re, im = _differential(symbols)
    out: NDArray[np.uint8] = np.stack((im < 0, re < 0), axis=1).astype(np.uint8).reshape(-1)
    return out


def d8psk_modulate(bits: ArrayLike) -> NDArray[np.complex128]:
    """Differential 8-PSK: a reference 1, then each symbol the last turned by ``p`` eighth turns,
    where ``p ^ (p >> 1)`` is the three bits' label (conventions: Differential PSK; ADR 0774)."""
    g = _groups(bits, 3, "D8PSK")
    m = 4 * g[:, 0] + 2 * g[:, 1] + g[:, 2]
    p = np.concatenate(([0], np.cumsum(m ^ (m >> 1) ^ (m >> 2)) % 8))
    out: NDArray[np.complex128] = _EIGHTH_TURNS[p]
    return out


def d8psk_demodulate(symbols: ArrayLike) -> NDArray[np.uint8]:
    """Differential 8-PSK detection: the step nearest the angle of ``z = y[n] conj(y[n-1])``, a
    zero ``z`` deciding 0 (conventions: Differential PSK; ADR 0774)."""
    re, im = _differential(symbols)
    # + 0.0 turns -0 into +0, so atan2 of a zero product is 0 whatever its zeros' signs
    angle = np.arctan2(im + 0.0, re + 0.0)
    p = np.mod(np.floor(angle / (np.pi / 4) + 0.5), 8).astype(np.int64)
    return _bits_of(p ^ (p >> 1), 3)


def fsk_modulate(
    bits: ArrayLike, order: int, samples_per_symbol: int, modulation_index: float
) -> NDArray[np.complex128]:
    """Continuous-phase M-FSK, natural binary labels, tone levels ``2m - (M - 1)`` at ``a*h/2``
    cycles per symbol (conventions: Bits and symbols, FSK; ADR 0054)."""
    k, sps, h = _fsk_args(order, samples_per_symbol, modulation_index)
    g = _groups(bits, k, f"{order}-FSK")
    _phase_bound(h, (int(order) - 1) * g.shape[0])
    if g.shape[0] == 0:  # no symbols: nothing as long as one symbol is made (ADR 0976)
        return np.zeros(0, np.complex128)
    m = g @ (1 << np.arange(k - 1, -1, -1))
    a = 2 * m - (int(order) - 1)
    start = np.concatenate(([0], np.cumsum(a)[:-1])) if a.size else a
    n = np.arange(sps)
    phi = np.pi * h * (start[:, None] + (a[:, None] * n[None, :]) / sps)
    out: NDArray[np.complex128] = (np.cos(phi) + 1j * np.sin(phi)).reshape(-1)
    return out


def fsk_demod_noncoherent(
    samples: ArrayLike, order: int, samples_per_symbol: int, modulation_index: float
) -> NDArray[np.uint8]:
    """Square-law M-FSK detection, one block of ``samples_per_symbol`` per symbol; the label with
    the most energy wins, ties to the smallest (conventions: Bits and symbols, FSK; ADR 0054)."""
    k, sps, h = _fsk_args(order, samples_per_symbol, modulation_index)
    _phase_bound(h, int(order) - 1)
    x = sample_values(np.asarray(samples), "samples").astype(np.complex128)
    if x.ndim != 1:
        raise ValueError("samples must be one-dimensional")
    if x.size % sps:
        raise ValueError("samples must be a multiple of samples_per_symbol")
    if not np.isfinite(x).all():
        raise ValueError("samples must be finite")
    if x.size == 0:  # no symbols: the sps-long tone references are not made (ADR 0976)
        return np.zeros(0, np.uint8)
    levels = 2 * np.arange(int(order)) - (int(order) - 1)
    psi = np.pi * h * ((levels[:, None] * np.arange(sps)[None, :]) / sps)
    ref = np.cos(psi) - 1j * np.sin(psi)
    xb = x.reshape(-1, sps)
    with np.errstate(over="ignore", invalid="ignore"):  # past the doubles: again below
        c = xb @ ref.T
        energy = c.real * c.real + c.imag * c.imag
    bad = ~(np.isfinite(energy).all(axis=1) & (energy.max(axis=1) >= 2.0**-968))
    if bad.any():  # the block times 2^-m, 2^m just above its largest part, exact (ADR 0884)
        blk = xb[bad]
        top = np.maximum(np.abs(blk.real), np.abs(blk.imag)).max(axis=1)
        e = np.where(top > 0, -np.frexp(top)[1], 0)[:, None]
        c = (np.ldexp(blk.real, e) + 1j * np.ldexp(blk.imag, e)) @ ref.T
        energy[bad] = c.real * c.real + c.imag * c.imag
    return _bits_of(np.argmax(energy, axis=1).astype(np.int64), k)


def msk_modulate(bits: ArrayLike, samples_per_symbol: int) -> NDArray[np.complex128]:
    """MSK: continuous-phase 2-FSK with modulation index 1/2, bit 1 turning the phase up a quarter
    turn over its symbol and bit 0 down; ``fsk_modulate(bits, 2, sps, 0.5)`` (conventions: Bits
    and symbols, MSK; ADR 0780)."""
    return fsk_modulate(bits, 2, samples_per_symbol, 0.5)


def _gmsk_pulse(tau: float, c: float) -> float:
    # p(tau) = 1 - p(-tau); for tau <= 0 the form below has no cancellation and no overflow
    if tau > 0:
        return 1.0 - _gmsk_pulse(-tau, c)
    y1, y2 = c * (tau + 0.5), c * (tau - 0.5)
    if y1 <= -14:
        return 0.0
    big1, big2 = math.erfc(-y1 / math.sqrt(2)) / 2, math.erfc(-y2 / math.sqrt(2)) / 2
    small1 = math.exp(-y1 * y1 / 2) / math.sqrt(2 * math.pi)
    return tau * (big1 - big2) + (big1 + big2) / 2 - small1 * math.expm1(c * (c * tau)) / c


def gmsk_modulate(bits: ArrayLike, samples_per_symbol: int, bt: float) -> NDArray[np.complex128]:
    """GMSK: MSK whose frequency pulse is smoothed by a Gaussian filter of 3 dB bandwidth ``bt``
    symbol rates, the phase ``pi/2 * sum_k a_k p(t - k - 1/2)`` over every bit (conventions: Bits
    and symbols, GMSK; ADR 0861)."""
    return _gaussian_fsk(bits, samples_per_symbol, bt, 0.5, "GMSK")


def gfsk_modulate(
    bits: ArrayLike, samples_per_symbol: int, bt: float, modulation_index: float
) -> NDArray[np.complex128]:
    """Binary GFSK: GMSK's Gaussian-smoothed phase pulse at modulation index ``h``, the phase
    ``pi h * sum_k a_k p(t - k - 1/2)``; at ``h = 1/2`` it is ``gmsk_modulate`` (conventions: Bits
    and symbols, GMSK; ADR 0864)."""
    h = real(modulation_index, "modulation_index")
    if h <= 0:
        raise ValueError("modulation_index must be positive")
    return _gaussian_fsk(bits, samples_per_symbol, bt, h, "GFSK")


def _gaussian_fsk(
    bits: ArrayLike, samples_per_symbol: int, bt: float, h: float, name: str
) -> NDArray[np.complex128]:
    sps = count(samples_per_symbol, "samples_per_symbol")
    if sps < 1:
        raise ValueError("samples_per_symbol must be at least 1")
    b = real(bt, "bt")
    if b <= 0:
        raise ValueError("bt must be positive")
    c = 2 * math.pi * b / math.sqrt(math.log(2))
    if math.isinf(c):  # checked with bt, before the bits, as in C# (ADR 0904)
        raise ValueError("bt is too large")
    a = 2 * _groups(bits, 1, name)[:, 0] - 1
    _phase_bound(h, a.size)
    n_bits, total = a.size, a.size * sps
    if not n_bits:
        return np.zeros(0, np.complex128)
    # offsets d = n - k*sps below lo give p = 0 and from hi on p = 1, with a sample to spare; at a
    # subnormal c the span 14/c is past the doubles, and the clamp alone sets lo and hi (ADR 0896)
    lo, hi = -(n_bits - 1) * sps, total
    if -14 / c * sps > lo:
        lo = max(math.floor(-14 / c * sps) - 1, lo)
    if (1 + 14 / c) * sps < hi:
        hi = min(math.ceil((1 + 14 / c) * sps) + 1, hi)
    table = np.array([_gmsk_pulse((2 * d - sps) / (2 * sps), c) for d in range(lo, hi)])
    u = np.zeros(total)
    u[::sps] = a
    part = np.convolve(u, table)[-lo : total - lo]
    before = np.concatenate(([0], np.cumsum(a)))
    whole = before[np.clip((np.arange(total) - hi) // sps + 1, 0, n_bits)]
    phi = np.pi * h * (whole + part)
    out: NDArray[np.complex128] = np.cos(phi) + 1j * np.sin(phi)
    return out


def gmsk_demodulate(samples: ArrayLike, samples_per_symbol: int) -> NDArray[np.uint8]:
    """Differential GMSK detection, one symbol apart: bit 1 where the phase rises from the first
    sample of a symbol to its last, ``Im(x[(k+1)sps - 1] conj(x[k sps])) > 0``; no phase
    reference needed (conventions: Bits and symbols, GMSK; ADR 0862)."""
    sps = count(samples_per_symbol, "samples_per_symbol")
    if sps < 2:
        raise ValueError("samples_per_symbol must be at least 2")
    x = sample_values(np.asarray(samples), "samples").astype(np.complex128)
    if x.ndim != 1:
        raise ValueError("samples must be one-dimensional")
    if x.size % sps:
        raise ValueError("samples must be a multiple of samples_per_symbol")
    if not np.isfinite(x).all():
        raise ValueError("samples must be finite")
    k = np.arange(x.size // sps)
    last, first = x[(k + 1) * sps - 1], x[k * sps]
    # the sign of Im u Re v - Re u Im v from mantissas and exponents, so neither product
    # overflows or underflows (ADR 0880)
    ma, ea = np.frexp(last.imag)
    md, ed = np.frexp(first.real)
    mb, eb = np.frexp(last.real)
    mc, ec = np.frexp(first.imag)
    p, q = ma * md, mb * mc
    with np.errstate(over="ignore", under="ignore"):
        im = np.where(q == 0, p, np.ldexp(p, (ea + ed) - (eb + ec)) - q)
    out: NDArray[np.uint8] = (im > 0).astype(np.uint8)
    return out


def msk_demodulate(samples: ArrayLike, samples_per_symbol: int) -> NDArray[np.uint8]:
    """Coherent MSK detection, the phase starting at 0 and the symbols aligned: the half-sine
    matched filter decides the phase at each symbol boundary, I at even boundaries and Q at odd,
    and the bits come from neighbouring decisions (conventions: Bits and symbols, MSK; ADR 0780)."""
    sps = count(samples_per_symbol, "samples_per_symbol")
    if sps < 2:
        raise ValueError("samples_per_symbol must be at least 2")
    x = sample_values(np.asarray(samples), "samples").astype(np.complex128)
    if x.ndim != 1:
        raise ValueError("samples must be one-dimensional")
    if x.size % sps:
        raise ValueError("samples must be a multiple of samples_per_symbol")
    if not np.isfinite(x).all():
        raise ValueError("samples must be finite")
    if x.size == 0:  # no symbols: the matched filter is not made (ADR 0976)
        return np.zeros(0, np.uint8)
    n = x.size // sps
    j = np.arange(-(sps - 1), sps)
    w = np.cos(np.pi * j / (2 * sps))
    d = np.ones(n + 1)
    scale = -(2 * sps - 1).bit_length()
    for k in range(1, n + 1):
        lo, hi = k * sps - (sps - 1), min(k * sps + sps, x.size)
        part = x.real[lo:hi] if k % 2 == 0 else x.imag[lo:hi]
        with np.errstate(over="ignore", invalid="ignore"):
            z = np.dot(w[: hi - lo], part)
        if not np.isfinite(z):  # past the doubles: the window times 2^-k, no sum can (ADR 0971)
            z = np.dot(w[: hi - lo], np.ldexp(part, scale))
        if z < 0:
            d[k] = -1.0
    a = d[1:] * d[:-1] * np.where(np.arange(n) % 2 == 0, 1.0, -1.0)
    return (a > 0).astype(np.uint8)


def _oqpsk_sps(samples_per_symbol: int) -> int:
    sps = count(samples_per_symbol, "samples_per_symbol")
    if sps < 2 or sps % 2:
        raise ValueError("samples_per_symbol must be even and at least 2")
    return sps


def oqpsk_modulate(bits: ArrayLike, samples_per_symbol: int) -> NDArray[np.complex128]:
    """Offset QPSK with rectangular pulses: the QPSK symbols' I held for ``sps`` samples from
    ``i*sps``, Q from ``i*sps + sps/2``; ``n*sps + sps/2`` samples, none for no bits
    (conventions: Bits and symbols, OQPSK; ADR 0781)."""
    sps = _oqpsk_sps(samples_per_symbol)
    s = qpsk_map(bits)
    if s.size == 0:
        return np.zeros(0, np.complex128)
    half = sps // 2
    out = np.zeros(s.size * sps + half, np.complex128)
    out.real[: s.size * sps] = np.repeat(s.real, sps)
    out.imag[half:] = np.repeat(s.imag, sps)
    return out


def _rail_sums(rail: NDArray[np.float64], n: int, sps: int) -> NDArray[np.float64]:
    """Each symbol's sum; where one passes the doubles, that symbol's samples times 2^-k, ``2^k``
    above ``sps``, so no sum can (ADR 0971)."""
    blocks = rail.reshape(n, sps)
    with np.errstate(over="ignore", invalid="ignore"):
        z = blocks.sum(axis=1)
    bad = ~np.isfinite(z)
    if bad.any():
        z[bad] = np.ldexp(blocks[bad], -sps.bit_length()).sum(axis=1)
    return z


def oqpsk_demodulate(samples: ArrayLike, samples_per_symbol: int) -> NDArray[np.uint8]:
    """Offset QPSK integrate-and-dump: each symbol's I summed over its ``sps`` samples and Q over
    its offset ones, bit 1 where a sum is negative (conventions: Bits and symbols, OQPSK; ADR
    0781)."""
    sps = _oqpsk_sps(samples_per_symbol)
    x = sample_values(np.asarray(samples), "samples").astype(np.complex128)
    if x.ndim != 1:
        raise ValueError("samples must be one-dimensional")
    half = sps // 2
    if x.size and (x.size <= half or (x.size - half) % sps):
        raise ValueError("samples must be a whole number of symbols plus samples_per_symbol/2")
    if not np.isfinite(x).all():
        raise ValueError("samples must be finite")
    n = (x.size - half) // sps if x.size else 0
    zi = _rail_sums(x.real[: n * sps], n, sps)
    zq = _rail_sums(x.imag[half : half + n * sps], n, sps)
    out = np.empty(2 * n, np.uint8)
    out[0::2] = zi < 0
    out[1::2] = zq < 0
    return out


def _ofdm_args(
    nfft: int, cp_len: int, subcarriers: ArrayLike | None
) -> tuple[int, int, NDArray[np.int64]]:
    n = count(nfft, "nfft")
    if n < 1:
        raise ValueError("nfft must be at least 1")
    cp = count(cp_len, "cp_len")
    if cp > n:
        raise ValueError("cp_len must be at most nfft")
    low = -(n // 2)
    if subcarriers is None:
        return n, cp, np.arange(low, low + n, dtype=np.int64)
    k = np.asarray(subcarriers)
    if k.ndim != 1 or k.size == 0 or k.dtype.kind not in "iu":
        raise ValueError("subcarriers must be a non-empty list of integers")
    if np.any(k < low) or np.any(k > low + n - 1):
        raise ValueError(f"subcarriers must lie in {low} ... {low + n - 1}")
    if np.unique(k).size != k.size:
        raise ValueError("subcarriers must be distinct")
    return n, cp, k.astype(np.int64)


def _finite_complex(x: ArrayLike, what: str) -> NDArray[np.complex128]:
    # numbers as every other sample input, object arrays included (ADR 0986)
    z = sample_values(np.asarray(x), what).astype(np.complex128)
    if z.ndim != 1:
        raise ValueError(f"{what} must be one-dimensional")
    if not np.isfinite(z).all():
        raise ValueError(f"{what} must be finite")
    return z


def _unitary_blocks(
    blocks: NDArray[np.complex128],
    transform: Callable[..., NDArray[np.complex128]],
    gain: float,
    what: str,
) -> NDArray[np.complex128]:
    """Each row's transform times ``gain``; a row with a value past the doubles is transformed
    again at ``2^-e``, ``2^e`` above its largest part, and scaled back (ADR 0974)."""
    with np.errstate(over="ignore", invalid="ignore"):
        out = transform(blocks, axis=1) * gain
    bad = ~np.isfinite(out).all(axis=1)
    if bad.any():
        rows = blocks[bad]
        top = np.maximum(np.abs(rows.real), np.abs(rows.imag)).max(axis=1)
        e = np.frexp(top)[1][:, None]
        z = transform(np.ldexp(rows.real, -e) + 1j * np.ldexp(rows.imag, -e), axis=1) * gain
        with np.errstate(over="ignore"):
            re, im = np.ldexp(z.real, e), np.ldexp(z.imag, e)
        if not (np.isfinite(re).all() and np.isfinite(im).all()):
            raise ValueError(f"{what} past the doubles")
        out[bad] = re + 1j * im
    return out


def ofdm_modulate(
    symbols: ArrayLike, nfft: int, cp_len: int, subcarriers: ArrayLike | None = None
) -> NDArray[np.complex128]:
    """OFDM blocks: symbols on the listed subcarriers, unitary inverse DFT of ``nfft``, cyclic
    prefix of ``cp_len`` (conventions: Bits and symbols, OFDM; ADR 0060)."""
    n, cp, k = _ofdm_args(nfft, cp_len, subcarriers)
    s = _finite_complex(symbols, "symbols")
    if s.size % k.size:
        raise ValueError("symbols must fill a whole number of blocks")
    spectra = np.zeros((s.size // k.size, n), dtype=np.complex128)
    spectra[:, k % n] = s.reshape(-1, k.size)
    blocks = _unitary_blocks(spectra, np.fft.ifft, math.sqrt(n), "symbols give a sample")
    out: NDArray[np.complex128] = np.concatenate([blocks[:, n - cp :], blocks], axis=1).reshape(-1)
    return out


def ofdm_demodulate(
    samples: ArrayLike, nfft: int, cp_len: int, subcarriers: ArrayLike | None = None
) -> NDArray[np.complex128]:
    """Drop each block's cyclic prefix, take the unitary DFT of ``nfft``, and read the listed
    subcarriers in order (conventions: Bits and symbols, OFDM; ADR 0060)."""
    n, cp, k = _ofdm_args(nfft, cp_len, subcarriers)
    x = _finite_complex(samples, "samples")
    if x.size % (n + cp):
        raise ValueError("samples must be a whole number of blocks of nfft + cp_len")
    blocks = x.reshape(-1, n + cp)[:, cp:]
    spectra = _unitary_blocks(blocks, np.fft.fft, 1 / math.sqrt(n), "samples give a symbol")
    out: NDArray[np.complex128] = spectra[:, k % n].reshape(-1)
    return out


def _message(message: ArrayLike) -> NDArray[np.float64]:
    x = reals(message, "message")
    if x.ndim != 1:
        raise ValueError("message must be one-dimensional")
    if not np.isfinite(x).all():
        raise ValueError("message must be finite")
    return x


def _received(samples: ArrayLike) -> NDArray[np.complex128]:
    x = sample_values(np.asarray(samples), "samples").astype(np.complex128)
    if x.ndim != 1:
        raise ValueError("samples must be one-dimensional")
    if not np.isfinite(x).all():
        raise ValueError("samples must be finite")
    return x


def _scale(value: float, what: str) -> float:
    v = real(value, what)
    if not v > 0:
        raise ValueError(f"{what} must be positive")
    return v


def _finite_result(y: NDArray[Any], what: str) -> None:
    # computed under np.errstate(over="ignore"): an overflow is refused here, not warned of
    if not np.isfinite(y).all():
        raise ValueError(f"{what} is past the doubles")


def _cycles_per_sample(deviation: float, sample_rate: float) -> float:
    r = _scale(deviation, "deviation") / _scale(sample_rate, "sample_rate")
    if not (math.isfinite(r) and r > 0):
        raise ValueError("deviation/sample_rate must be positive and finite")
    return r


def am_modulate(message: ArrayLike, modulation_index: float) -> NDArray[np.complex128]:
    """Double-sideband AM with carrier at complex baseband, ``1 + mu*x[n]`` (conventions: Analog
    modulation; ADR 0764)."""
    mu = _scale(modulation_index, "modulation_index")  # before the message, as in C# (ADR 0985)
    x = _message(message)
    with np.errstate(over="ignore"):
        y = 1.0 + mu * x
    _finite_result(y, "1 + modulation_index*message")
    return y.astype(np.complex128)


def am_demodulate(samples: ArrayLike, modulation_index: float) -> NDArray[np.float64]:
    """Envelope detection of AM, ``(|y[n]| - 1)/mu`` (conventions: Analog modulation; ADR
    0764)."""
    mu = _scale(modulation_index, "modulation_index")
    y = _received(samples)
    with np.errstate(over="ignore"):
        out: NDArray[np.float64] = (np.hypot(y.real, y.imag) - 1.0) / mu
    _finite_result(out, "the demodulated message")
    return out


def fm_modulate(message: ArrayLike, deviation: float, sample_rate: float) -> NDArray[np.complex128]:
    """FM of unit amplitude: the phase in cycles is the running sum of the message times
    ``deviation/sample_rate``, reduced by its exact remainder (conventions: Analog modulation;
    ADR 0764)."""
    r = _cycles_per_sample(deviation, sample_rate)  # before the message, as in C# (ADR 0985)
    x = _message(message)
    with np.errstate(over="ignore", invalid="ignore"):
        nu = np.cumsum(x) * r
    _finite_result(nu, "the phase")
    phi = (2.0 * np.pi) * (nu - np.round(nu))
    out: NDArray[np.complex128] = np.cos(phi) + 1j * np.sin(phi)
    return out


def _unit_scaled(y: NDArray[np.complex128]) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    # each sample times the power of 2 that puts its larger part in [1/2, 1); 0 stays 0
    e = np.frexp(np.maximum(np.abs(y.real), np.abs(y.imag)))[1]
    return np.ldexp(y.real, -e), np.ldexp(y.imag, -e)


def fm_demodulate(samples: ArrayLike, deviation: float, sample_rate: float) -> NDArray[np.float64]:
    """FM discriminator, the angle between neighbouring samples over ``2*pi`` and
    ``deviation/sample_rate``, the sample before the first 1 (conventions: Analog modulation;
    ADR 0764)."""
    r = _cycles_per_sample(deviation, sample_rate)
    y = _received(samples)
    i, q = _unit_scaled(y)
    pi, pq = np.concatenate(([1.0], i[:-1])), np.concatenate(([0.0], q[:-1]))
    re = i * pi + q * pq
    im = q * pi - i * pq
    theta = np.arctan2(im + 0.0, re)
    zero = (y == 0) | np.concatenate(([False], y[:-1] == 0))
    theta[zero] = 0.0
    with np.errstate(over="ignore"):
        out: NDArray[np.float64] = (theta / (2.0 * np.pi)) / r
    _finite_result(out, "the demodulated message")
    return out


def fm_pll_demodulate(
    samples: ArrayLike, deviation: float, sample_rate: float, kp: float, ki: float
) -> NDArray[np.float64]:
    """PLL FM demodulator: a second-order phase-locked loop whose frequency word, over ``2*pi``
    and ``deviation/sample_rate``, is the message (conventions: Analog modulation; ADR 0926)."""
    r = _cycles_per_sample(deviation, sample_rate)
    y = _received(samples)
    gains = []
    for value, what in ((kp, "kp"), (ki, "ki")):
        g = real(value, what)
        if g < 0:
            raise ValueError(f"{what} must not be negative")
        gains.append(g)
    a, b = gains
    i, q = _unit_scaled(y)
    out = np.empty(y.size)
    phi = v = 0.0
    for n, (yi, yq, nonzero) in enumerate(
        zip(i.tolist(), q.tolist(), (y != 0).tolist(), strict=True)
    ):
        e = 0.0
        if nonzero:
            c, s = math.cos(phi), math.sin(phi)
            e = math.atan2((yq * c - yi * s) + 0.0, yi * c + yq * s)
        v += b * e
        w = a * e + v
        x = w / (2.0 * math.pi) / r
        if not math.isfinite(x):
            raise ValueError("the demodulated message is past the doubles")
        out[n] = x
        phi += w
        phi -= math.tau * round(phi / math.tau)
    return out


def _emphasis(time_constant: float, sample_rate: float) -> tuple[float, float]:
    # a = e^-T and c = 1 - a, T = 1/(time_constant*sample_rate)
    p = _scale(time_constant, "time_constant") * _scale(sample_rate, "sample_rate")
    if not math.isfinite(p):
        raise ValueError("time_constant*sample_rate must be finite")
    if p == 0:
        raise ValueError("time_constant*sample_rate must be positive")
    t = 1.0 / p
    return math.exp(-t), -math.expm1(-t)


def fm_deemphasis(
    message: ArrayLike, time_constant: float, sample_rate: float
) -> NDArray[np.float64]:
    """FM de-emphasis, the one-pole low-pass ``y[n] = c x[n] + a y[n-1]`` with ``a = e^-T``,
    ``c = 1 - a``, ``T = 1/(time_constant*sample_rate)``, ``y[-1] = 0`` (conventions: Analog
    modulation; ADR 0927)."""
    a, c = _emphasis(time_constant, sample_rate)
    x = _message(message)
    out = np.empty(x.size)
    prev = 0.0
    for n, v in enumerate(x.tolist()):
        prev = c * v + a * prev
        out[n] = prev
    return out


def fm_preemphasis(
    message: ArrayLike, time_constant: float, sample_rate: float
) -> NDArray[np.float64]:
    """FM pre-emphasis, the inverse of ``fm_deemphasis``: ``y[n] = (x[n] - a x[n-1])/c``,
    ``x[-1] = 0`` (conventions: Analog modulation; ADR 0927)."""
    a, c = _emphasis(time_constant, sample_rate)
    x = _message(message)
    before = np.concatenate(([0.0], x[:-1]))
    with np.errstate(over="ignore"):
        out: NDArray[np.float64] = (x - a * before) / c
    _finite_result(out, "the pre-emphasized message")
    return out


def _channel(x: ArrayLike, what: str) -> NDArray[np.float64]:
    v = reals(x, what)
    if v.ndim != 1:
        raise ValueError(f"{what} must be one-dimensional")
    if not np.isfinite(v).all():
        raise ValueError(f"{what} must be finite")
    return v


def fm_stereo_composite(
    left: ArrayLike,
    right: ArrayLike,
    pilot_frequency: float,
    sample_rate: float,
    pilot_level: float,
) -> NDArray[np.float64]:
    """The FM stereo multiplex ``(1 - p)(M + S sin 2theta) + p sin theta``, ``M = L/2 + R/2``,
    ``S = L/2 - R/2``, ``theta = 2 pi u``, ``u`` the pilot's cycles ``nu*n`` less
    ``round(nu*n)``, ``nu = fmod(pilot_frequency, sample_rate)/sample_rate`` (conventions:
    Analog modulation; ADR 0928)."""
    lt, rt = _channel(left, "left"), _channel(right, "right")
    if lt.size != rt.size:
        raise ValueError("left and right must be the same length")
    fp, fs = _scale(pilot_frequency, "pilot_frequency"), _scale(sample_rate, "sample_rate")
    p = real(pilot_level, "pilot_level")
    if not 0 <= p < 1:
        raise ValueError("pilot_level must be in [0, 1)")
    k = np.arange(lt.size) * (math.fmod(fp, fs) / fs)
    theta = (2.0 * math.pi) * (k - np.round(k))
    mid, side = 0.5 * lt + 0.5 * rt, 0.5 * lt - 0.5 * rt
    out: NDArray[np.float64] = (1.0 - p) * (mid + side * np.sin(2.0 * theta)) + p * np.sin(theta)
    return out


def fm_stereo_decode(
    composite: ArrayLike,
    pilot_frequency: float,
    sample_rate: float,
    pilot_level: float,
    taps: ArrayLike,
) -> LeftRight:
    """Decode an FM stereo multiplex with its own pilot phase ``theta`` (as
    ``fm_stereo_composite``): ``m = h * c``, ``d = h * (c sin 2theta)``, ``h`` the causal FIR
    ``taps``, ``left = (m + 2d)/(1 - p)`` and ``right = (m - 2d)/(1 - p)`` (conventions: Analog
    modulation; ADR 0936)."""
    c = _channel(composite, "composite")
    fp, fs = _scale(pilot_frequency, "pilot_frequency"), _scale(sample_rate, "sample_rate")
    k = np.arange(c.size) * (math.fmod(fp, fs) / fs)
    theta = np.asarray((2.0 * math.pi) * (k - np.round(k)), dtype=np.float64)
    return _demultiplex(c, theta, pilot_level, taps)


def fm_stereo_pilot_phase(
    signal: ArrayLike, pilot_frequency: float, sample_rate: float, kp: float, ki: float
) -> NDArray[np.float64]:
    """The pilot phase found by a second-order phase-locked loop: ``phi = v = 0`` at the
    start, and for each sample the output is ``phi``, then ``e = x cos phi``,
    ``v <- v + ki e``, ``phi <- phi + w0 + kp e + v``, wrapped to ``[-pi, pi]``, ``w0`` the
    nominal pilot's radians per sample (conventions: Analog modulation; ADR 0937)."""
    x = _channel(signal, "signal")
    fp, fs = _scale(pilot_frequency, "pilot_frequency"), _scale(sample_rate, "sample_rate")
    gains = []
    for value, what in ((kp, "kp"), (ki, "ki")):
        g = real(value, what)
        if g < 0:
            raise ValueError(f"{what} must not be negative")
        gains.append(g)
    a, b = gains
    w0 = 2.0 * math.pi * (math.fmod(fp, fs) / fs)
    out = np.empty(x.size)
    phi = v = 0.0
    for n, s in enumerate(x.tolist()):
        out[n] = phi
        e = s * math.cos(phi)
        v += b * e
        phi += w0 + a * e + v
        if not math.isfinite(phi):
            raise ValueError("the loop's phase is past the doubles")
        phi -= math.tau * round(phi / math.tau)
    return out


def fm_stereo_pilot_level(
    signal: ArrayLike, phase: ArrayLike, smoothing: float
) -> NDArray[np.float64]:
    """The pilot level, a lock detector for :func:`fm_stereo_pilot_phase`: ``y = 0`` at the
    start, and for each sample ``z = (2 x) sin phase``, ``y <- y + s (z - y)``, and the output
    is ``y``. For a pilot ``a sin theta`` the mean of ``z`` is ``a cos(theta - phase)``, so a
    locked loop reads the pilot's amplitude and an unlocked one about 0 (conventions: Analog
    modulation; ADR 0939)."""
    x = _channel(signal, "signal")
    ph = _channel(phase, "phase")
    if ph.size != x.size:
        raise ValueError("phase must be as long as signal")
    s = real(smoothing, "smoothing")
    if not 0 < s <= 1:
        raise ValueError("smoothing must be in (0, 1]")
    out = np.empty(x.size)
    y = 0.0
    for n, (v, p) in enumerate(zip(x.tolist(), ph.tolist(), strict=True)):
        z = (2.0 * v) * math.sin(p)
        d = z - y
        if math.isinf(d):
            # z and y of opposite signs near the ends of the doubles: the new level lies between
            # them, so take the step in halves (ADR 0946), held between them where the halves
            # round past one (ADR 0949)
            h = s * (0.5 * z - 0.5 * y)
            y = min(max((y + h) + h, min(y, z)), max(y, z))
        else:
            y += s * d
        if not math.isfinite(y):
            raise ValueError("the pilot level is past the doubles")
        out[n] = y
    return out


def fm_stereo_demultiplex(
    composite: ArrayLike, phase: ArrayLike, pilot_level: float, taps: ArrayLike
) -> LeftRight:
    """Decode an FM stereo multiplex with a given pilot phase, as from
    ``fm_stereo_pilot_phase``: ``m = h * c``, ``d = h * (c sin 2phase)``, ``h`` the causal FIR
    ``taps``, ``left = (m + 2d)/(1 - p)`` and ``right = (m - 2d)/(1 - p)`` (conventions: Analog
    modulation; ADR 0937)."""
    c = _channel(composite, "composite")
    theta = _channel(phase, "phase")
    if theta.size != c.size:
        raise ValueError("phase must be as long as composite")
    return _demultiplex(c, theta, pilot_level, taps)


def _demultiplex(
    c: NDArray[np.float64], theta: NDArray[np.float64], pilot_level: float, taps: ArrayLike
) -> LeftRight:
    p = real(pilot_level, "pilot_level")
    if not 0 <= p < 1:
        raise ValueError("pilot_level must be in [0, 1)")
    mid_filter, side_filter = FirFilter(taps), FirFilter(taps)
    with np.errstate(over="ignore", invalid="ignore"):
        m = np.asarray(mid_filter.process(c), dtype=np.float64)
        d = np.asarray(side_filter.process(c * np.sin(2.0 * theta)), dtype=np.float64)
        left = (m + 2.0 * d) / (1.0 - p)
        right = (m - 2.0 * d) / (1.0 - p)
    _finite_result(left, "the decoded left channel")
    _finite_result(right, "the decoded right channel")
    return LeftRight(left, right)


def pm_modulate(message: ArrayLike, deviation: float) -> NDArray[np.complex128]:
    """PM of unit amplitude, ``e^{j k x[n]}``, ``k`` in radians per unit (conventions: Analog
    modulation; ADR 0764)."""
    k = _scale(deviation, "deviation")  # before the message, as in C# (ADR 0985)
    x = _message(message)
    with np.errstate(over="ignore"):
        phi = k * x
    _finite_result(phi, "the phase")
    out: NDArray[np.complex128] = np.cos(phi) + 1j * np.sin(phi)
    return out


def pm_demodulate(samples: ArrayLike, deviation: float) -> NDArray[np.float64]:
    """PM detection, the angle of each sample in ``(-pi, pi]`` over ``k``, 0 for a sample of 0
    (conventions: Analog modulation; ADR 0764)."""
    k = _scale(deviation, "deviation")
    y = _received(samples)
    theta = np.arctan2(y.imag + 0.0, y.real)
    theta[y == 0] = 0.0
    with np.errstate(over="ignore"):
        out: NDArray[np.float64] = theta / k
    _finite_result(out, "the demodulated message")
    return out


def ssb_modulate(message: ArrayLike, sideband: str = "upper") -> NDArray[np.complex128]:
    """Single-sideband AM, suppressed carrier: the analytic signal of the message for the upper
    sideband, its conjugate for the lower (conventions: Analog modulation; ADR 0765)."""
    if sideband not in ("upper", "lower"):
        raise ValueError('sideband must be "upper" or "lower"')
    x = _message(message)
    if x.size == 0:
        return np.zeros(0, np.complex128)
    z = analytic_signal(x)
    _finite_result(z, "the Hilbert transform")
    out: NDArray[np.complex128] = z if sideband == "upper" else np.conj(z)
    return out


def ssb_demodulate(samples: ArrayLike, phase: float = 0.0) -> NDArray[np.float64]:
    """Coherent detection of single-sideband AM, ``I cos(phase) + Q sin(phase)`` (conventions:
    Analog modulation; ADR 0765)."""
    phi = real(phase, "phase")
    y = _received(samples)
    with np.errstate(over="ignore", invalid="ignore"):
        out: NDArray[np.float64] = y.real * math.cos(phi) + y.imag * math.sin(phi)
    _finite_result(out, "the demodulated message")
    return out


def am_depth(samples: ArrayLike) -> float:
    """AM depth, the envelope's ``(max - min)/(max + min)`` (conventions: Analog modulation;
    ADR 0767)."""
    y = _received(samples)
    if y.size == 0:
        raise ValueError("samples must not be empty")
    top = float(max(np.max(np.abs(y.real)), np.max(np.abs(y.imag))))
    if top == 0:
        raise ValueError("samples must not all be zero")
    s = math.frexp(top)[1]  # the largest part in [1/2, 1): no envelope overflows
    e = np.hypot(np.ldexp(y.real, -s), np.ldexp(y.imag, -s))
    rho = float(np.min(e)) / float(np.max(e))
    return (1.0 - rho) / (1.0 + rho)


def fm_deviation(samples: ArrayLike, sample_rate: float) -> float:
    """Peak FM deviation, half the spread of the discriminator's frequencies (conventions:
    Analog modulation; ADR 0767)."""
    fs = _scale(sample_rate, "sample_rate")
    y = _received(samples)
    if y.size < 2:
        raise ValueError("samples must hold at least 2 values")
    if np.any(y == 0):
        raise ValueError("samples must be nonzero")
    i, q = _unit_scaled(y)
    re = i[1:] * i[:-1] + q[1:] * q[:-1]
    im = q[1:] * i[:-1] - i[1:] * q[:-1]
    c = np.arctan2(im + 0.0, re) / (2.0 * np.pi)
    return fs * ((float(np.max(c)) - float(np.min(c))) / 2.0)


def pm_deviation(samples: ArrayLike) -> float:
    """Peak PM deviation in radians, half the spread of the phase unwrapped by summing the
    discriminator's angles left to right (conventions: Analog modulation; ADR 0768)."""
    y = _received(samples)
    if y.size == 0:
        raise ValueError("samples must not be empty")
    if np.any(y == 0):
        raise ValueError("samples must be nonzero")
    i, q = _unit_scaled(y)
    re = i[1:] * i[:-1] + q[1:] * q[:-1]
    im = q[1:] * i[:-1] - i[1:] * q[:-1]
    p = np.concatenate(([0.0], np.cumsum(np.arctan2(im + 0.0, re))))
    return (float(np.max(p)) - float(np.min(p))) / 2.0
