"""Early-late gate timing recovery against its definition and a shaped link (conventions:
Synchronization, Tracking loops; ADR 0925)."""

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
    r = sf.early_late_timing(ramp, 4, 0.0, 0.0, start=2.0)
    np.testing.assert_array_equal(r.positions, [2, 6, 10])
    np.testing.assert_array_equal(r.errors, [20, 0, -20])
    np.testing.assert_allclose(r.symbols, [ramp[2], ramp[6], ramp[10]], atol=1e-15)


def test_outside_is_zero() -> None:
    r = sf.early_late_timing([3.0, 1.0, 2.0, 5.0, 4.0], 4, 0.0, 0.0)
    np.testing.assert_array_equal(r.errors, [-6, 8])


def test_odd_samples_per_symbol_reads_between_samples() -> None:
    y = np.cos(0.3 * np.arange(40)) + 0.5j * np.sin(0.7 * np.arange(40))
    r = sf.early_late_timing(y, 3, 0.0, 0.0, start=6.0)
    half = sf.fractional_delay(y, 0.5, half_width=8)  # half[n] = z(n - 0.5)
    want = [
        complex(y[t]).conjugate() * (complex(half[t - 1]) - complex(half[t + 2]))
        for t in range(6, 36, 3)
    ]
    np.testing.assert_allclose(r.errors[:10], np.real(want), rtol=0, atol=1e-12)


@pytest.mark.parametrize("qpsk", [False, True])
def test_positive_when_late(qpsk: bool) -> None:
    rx, first, _ = _link(1500, 0.0, qpsk)
    late = sf.early_late_timing(rx, SPS, 0.0, 0.0, start=first + 0.3).errors[1:1400]
    early = sf.early_late_timing(rx, SPS, 0.0, 0.0, start=first - 0.3).errors[1:1400]
    on = sf.early_late_timing(rx, SPS, 0.0, 0.0, start=first).errors[1:1400]
    assert late.mean() > 0.03 and early.mean() < -0.03
    assert abs(on.mean()) < 0.02 * late.mean()


@pytest.mark.parametrize("qpsk", [False, True])
def test_closed_loop_finds_the_delay(qpsk: bool) -> None:
    rx, first, sym = _link(3000, 2.3, qpsk)
    clean, _, _ = _link(1500, 0.0, qpsk)
    late = sf.early_late_timing(clean, SPS, 0.0, 0.0, start=first + 0.1).errors[1:1400]
    early = sf.early_late_timing(clean, SPS, 0.0, 0.0, start=first - 0.1).errors[1:1400]
    kp, ki = sf.pi_loop_gains(0.003, 1 / math.sqrt(2), float(late.mean() - early.mean()) / 0.2)
    r = sf.early_late_timing(rx, SPS, kp, ki, start=first + 1.0)
    # the detector's pattern noise leaves jitter and a small bias that both grow with the loop
    # bandwidth: about 0.05 and 0.03 samples for BPSK here, less for QPSK
    off = r.positions[1500:2900] % SPS - (first + 2.3) % SPS
    assert abs(off.mean()) < 0.1 and off.std() < 0.05
    k0 = round(float(r.positions[2000] - first - 2.3) / SPS)
    got = r.symbols[2000:2900]
    want = sym[k0 : k0 + 900]
    assert np.all(np.sign(got.real) == np.sign(want.real))
    if qpsk:
        assert np.all(np.sign(got.imag) == np.sign(want.imag))


def test_reads_half_a_symbol_either_side() -> None:
    y = np.zeros(64, dtype=np.complex128)
    y[::8] = 1.0
    a = sf.early_late_timing(y, 8, 0.0, 0.0, half_width=2)
    np.testing.assert_array_equal(a.errors, 0)
    y[4::8] = 5.0
    b = sf.early_late_timing(y, 8, 0.0, 0.0, half_width=2)
    # the first symbol's early point is outside; every other symbol sees 5 both sides
    np.testing.assert_array_equal(b.errors[1:], 0)
    assert b.errors[0] == -5.0


def test_empty_and_past_the_end() -> None:
    assert sf.early_late_timing([], 4, 0.1, 0.01).symbols.size == 0
    assert sf.early_late_timing([1.0, 2.0, 3.0], 2, 0.1, 0.0, start=2.5).positions.size == 0


@pytest.mark.parametrize(
    "call",
    [
        lambda: sf.early_late_timing([[1.0, 2.0]], 2, 0.1, 0.0),
        lambda: sf.early_late_timing([1.0, 2.0], 1, 0.1, 0.0),
        lambda: sf.early_late_timing([1.0, 2.0], 2, -0.1, 0.0),
        lambda: sf.early_late_timing([1.0, 2.0], 2, 0.1, math.nan),
        lambda: sf.early_late_timing([1.0, 2.0], 2, 0.1, 0.0, start=-1.0),
        lambda: sf.early_late_timing([1.0, 2.0], 2, 0.1, 0.0, half_width=0),
        lambda: sf.early_late_timing([1.0, math.inf], 2, 0.1, 0.0),
    ],
)
def test_bad_arguments_raise(call: object) -> None:
    with pytest.raises(ValueError):
        call()  # type: ignore[operator]
