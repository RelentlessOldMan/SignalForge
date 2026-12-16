"""Mueller and Muller timing recovery against its definition and a shaped link (conventions:
Synchronization, Tracking loops; ADR 0924)."""

from __future__ import annotations

import math

import numpy as np
import pytest
from numpy.typing import NDArray

import signalforge as sf

SPS = 4


def _link(
    nsym: int, delay: float, qpsk: bool
) -> tuple[NDArray[np.complex128], int, NDArray[np.complex128]]:
    bits = sf.prbs(15, (2 if qpsk else 1) * nsym)
    sym = sf.qpsk_map(bits) if qpsk else sf.bpsk_map(bits)
    h = sf.rrc_taps(0.35, SPS, 10)
    tx = np.concatenate([sf.pulse_shape(sym, h, SPS), np.zeros(64)])
    rx = sf.convolve(sf.fractional_delay(tx, delay), h)
    return np.asarray(rx, dtype=np.complex128), h.size - 1, np.asarray(sym, dtype=np.complex128)


def test_on_grid_by_hand() -> None:
    ramp = [complex(n - 6, 3 - n / 2) for n in range(14)]
    r = sf.mueller_muller_timing(ramp, 4, 0.0, 0.0, start=1.0)
    np.testing.assert_array_equal(r.positions, [1, 5, 9, 13])
    np.testing.assert_array_equal(r.errors, [0, 6, 3, -6])
    np.testing.assert_allclose(r.symbols, [ramp[1], ramp[5], ramp[9], ramp[13]], atol=1e-15)


def test_a_zero_part_decides_plus_one() -> None:
    r = sf.mueller_muller_timing([1j, 0, 2], 2, 0.0, 0.0)
    np.testing.assert_array_equal(r.errors, [0, -1])


@pytest.mark.parametrize("qpsk", [False, True])
def test_positive_when_late(qpsk: bool) -> None:
    rx, first, _ = _link(1500, 0.0, qpsk)
    late = sf.mueller_muller_timing(rx, SPS, 0.0, 0.0, start=first + 0.3).errors[1:1400]
    early = sf.mueller_muller_timing(rx, SPS, 0.0, 0.0, start=first - 0.3).errors[1:1400]
    on = sf.mueller_muller_timing(rx, SPS, 0.0, 0.0, start=first).errors[1:1400]
    assert late.mean() > 0.1 and early.mean() < -0.1
    assert abs(on.mean()) < 0.02 * late.mean()


@pytest.mark.parametrize("qpsk", [False, True])
def test_closed_loop_finds_the_delay(qpsk: bool) -> None:
    rx, first, sym = _link(3000, 2.3, qpsk)
    clean, _, _ = _link(1500, 0.0, qpsk)
    late = sf.mueller_muller_timing(clean, SPS, 0.0, 0.0, start=first + 0.1).errors[1:1400]
    early = sf.mueller_muller_timing(clean, SPS, 0.0, 0.0, start=first - 0.1).errors[1:1400]
    kp, ki = sf.pi_loop_gains(0.01, 1 / math.sqrt(2), float(late.mean() - early.mean()) / 0.2)
    r = sf.mueller_muller_timing(rx, SPS, kp, ki, start=first + 1.0)
    np.testing.assert_allclose(r.positions[1500:2900] % SPS, (first + 2.3) % SPS, atol=0.02)
    k0 = round(float(r.positions[2000] - first - 2.3) / SPS)
    got = r.symbols[2000:2900]
    want = sym[k0 : k0 + 900]
    assert np.all(np.sign(got.real) == np.sign(want.real))
    if qpsk:
        assert np.all(np.sign(got.imag) == np.sign(want.imag))


def test_reads_one_point_per_symbol() -> None:
    # unlike Gardner, nothing between symbols is read: changing a sample far from every symbol
    # position (beyond the kernel's half width) leaves the result alone
    y = np.zeros(64, dtype=np.complex128)
    y[::16] = 1.0
    y[8::16] = -1.0
    a = sf.mueller_muller_timing(y, 8, 0.0, 0.0, half_width=2)
    y[4::8] = 5.0
    b = sf.mueller_muller_timing(y, 8, 0.0, 0.0, half_width=2)
    np.testing.assert_array_equal(a.errors, b.errors)
    g = sf.gardner_timing(y, 8, 0.0, 0.0, half_width=2)
    assert np.any(g.errors != 0)


def test_empty_and_past_the_end() -> None:
    assert sf.mueller_muller_timing([], 4, 0.1, 0.01).symbols.size == 0
    assert sf.mueller_muller_timing([1.0, 2.0, 3.0], 2, 0.1, 0.0, start=2.5).positions.size == 0


@pytest.mark.parametrize(
    "call",
    [
        lambda: sf.mueller_muller_timing([[1.0, 2.0]], 2, 0.1, 0.0),
        lambda: sf.mueller_muller_timing([1.0, 2.0], 1, 0.1, 0.0),
        lambda: sf.mueller_muller_timing([1.0, 2.0], 2, -0.1, 0.0),
        lambda: sf.mueller_muller_timing([1.0, 2.0], 2, 0.1, math.nan),
        lambda: sf.mueller_muller_timing([1.0, 2.0], 2, 0.1, 0.0, start=-1.0),
        lambda: sf.mueller_muller_timing([1.0, 2.0], 2, 0.1, 0.0, half_width=0),
        lambda: sf.mueller_muller_timing([1.0, math.inf], 2, 0.1, 0.0),
    ],
)
def test_bad_arguments_raise(call: object) -> None:
    with pytest.raises(ValueError):
        call()  # type: ignore[operator]
