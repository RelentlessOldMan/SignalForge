"""MSK: the modulator, its coherent detector and its bit error rate (conventions: Bits and
symbols, MSK; MSK BER theory; ADR 0780)."""

from __future__ import annotations

import math

import numpy as np
import pytest

from signalforge import (
    awgn,
    fsk_modulate,
    msk_ber_theory,
    msk_demodulate,
    msk_modulate,
    qpsk_ber_theory,
)


@pytest.mark.parametrize("sps", [1, 2, 3, 8])
def test_is_binary_fsk_at_half_index(sps: int) -> None:
    bits = np.random.default_rng(sps).integers(0, 2, 50)
    x = msk_modulate(bits, sps)
    assert np.array_equal(x, fsk_modulate(bits, 2, sps, 0.5))
    # each bit turns the phase a quarter turn, up for 1 and down for 0
    turns = np.concatenate(([0], np.cumsum(2 * bits - 1)))[:-1]
    assert np.allclose(x[::sps], np.exp(0.5j * np.pi * turns), atol=1e-12)


@pytest.mark.parametrize("sps", [2, 3, 4, 8, 16])
def test_round_trip_with_gain(sps: int) -> None:
    bits = np.random.default_rng(sps + 20).integers(0, 2, 301)
    x = msk_modulate(bits, sps)
    assert np.array_equal(msk_demodulate(0.3 * x, sps), bits)
    # a phase of pi flips every decision but the first, taken as +1, so only bit 0 flips
    flipped = bits.copy()
    flipped[0] ^= 1
    assert np.array_equal(msk_demodulate(-x, sps), flipped)


def test_one_boundary_flips_two_bits() -> None:
    bits = np.array([1, 1, 0, 1, 0, 0, 1, 0])
    for k in range(1, 8):
        x = msk_modulate(bits, 4)
        window = slice(4 * k - 3, 4 * k + 4)
        if k % 2:  # odd boundaries are read on Q, even ones on I
            x[window] = x[window].real - 1j * x[window].imag
        else:
            x[window] = -x[window].real + 1j * x[window].imag
        want = bits.copy()
        want[k - 1] ^= 1
        want[k] ^= 1
        assert np.array_equal(msk_demodulate(x, 4), want), k


def test_ties_decide_plus_one() -> None:
    assert msk_demodulate(np.zeros(12), 3).tolist() == [1, 0, 1, 0]
    assert msk_demodulate([1.0, 1.0, 1.0, 1.0], 2).tolist() == [1, 0]
    assert msk_demodulate(np.zeros(0, np.complex128), 4).size == 0


# About 960 errors at 6 dB: 3 sigma is under 10 %.
@pytest.mark.parametrize("a", [1.7, 1.7e308, 1.7e-300])
def test_sums_past_the_doubles(a: float) -> None:
    re = np.array([0, 0, 0, 0, 0, 1, 1, 1, -1, -1, -1, -1]) * a
    assert msk_demodulate(re + 1j * a, 4).tolist() == [1, 1, 0]


def test_monte_carlo_matches_theory() -> None:
    sps, db = 4, 6.0
    bits = np.random.default_rng(80).integers(0, 2, 200000)
    y = awgn(msk_modulate(bits, sps), db, sps, seed=80, signal_power=1.0)
    ber = np.mean(msk_demodulate(y, sps) != bits)
    assert ber == pytest.approx(msk_ber_theory(db), rel=0.12, abs=0)


def test_theory() -> None:
    assert msk_ber_theory(0.0) == pytest.approx(0.1449277, abs=1e-7)  # p = erfc(1)/2, by hand
    assert msk_ber_theory(-math.inf) == 0.5
    assert msk_ber_theory(math.inf) == 0.0
    for db in (-10.0, 0.0, 6.0, 10.0):  # differential decoding doubles errors at most
        assert qpsk_ber_theory(db) < msk_ber_theory(db) < 2 * qpsk_ber_theory(db)


def test_bad_arguments() -> None:
    with pytest.raises(ValueError, match="samples_per_symbol"):
        msk_modulate([0], 0)
    with pytest.raises(ValueError, match="0 or 1"):
        msk_modulate([0, 2], 4)
    with pytest.raises(ValueError, match="samples_per_symbol"):
        msk_demodulate(np.ones(4), 1)
    with pytest.raises(ValueError, match="multiple"):
        msk_demodulate(np.ones(5), 2)
    with pytest.raises(ValueError, match="finite"):
        msk_demodulate([1, np.nan], 2)
    with pytest.raises(ValueError, match="one-dimensional"):
        msk_demodulate(np.ones((2, 2)), 2)
    with pytest.raises(ValueError, match="NaN"):
        msk_ber_theory(math.nan)
