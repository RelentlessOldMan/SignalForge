"""Offset QPSK with rectangular pulses and its integrate-and-dump detector (conventions: Bits and
symbols, OQPSK; ADR 0781)."""

from __future__ import annotations

import numpy as np
import pytest

from signalforge import awgn, oqpsk_demodulate, oqpsk_modulate, qpsk_ber_theory, qpsk_map


@pytest.mark.parametrize("sps", [2, 4, 6, 16])
def test_offset_rails_and_envelope(sps: int) -> None:
    bits = np.random.default_rng(sps).integers(0, 2, 60)
    x = oqpsk_modulate(bits, sps)
    half, n = sps // 2, 30
    assert x.size == n * sps + half
    s = qpsk_map(bits)
    assert np.array_equal(x.real[: n * sps], np.repeat(s.real, sps))
    assert np.array_equal(x.imag[half:], np.repeat(s.imag, sps))
    assert not x.imag[:half].any() and not x.real[n * sps :].any()
    # I and Q never switch together, so the envelope stays at 1 between the half symbols
    assert np.allclose(np.abs(x[half : n * sps]), 1.0, atol=1e-15)


@pytest.mark.parametrize("sps", [2, 4, 8])
def test_round_trip_with_gain(sps: int) -> None:
    bits = np.random.default_rng(sps + 9).integers(0, 2, 400)
    assert np.array_equal(oqpsk_demodulate(0.2 * oqpsk_modulate(bits, sps), sps), bits)


def test_offset_is_needed() -> None:
    # plain QPSK (no delay on Q) read as OQPSK: Q's window takes half of each neighbour, so a
    # Q of -1 followed by +1 sums to 0 and decides bit 0
    bits = [0, 1, 0, 0]
    plain = np.concatenate((np.repeat(qpsk_map(bits), 4), np.zeros(2)))
    assert oqpsk_demodulate(plain, 4).tolist() == [0, 0, 0, 0]
    assert oqpsk_demodulate(oqpsk_modulate(bits, 4), 4).tolist() == bits


def test_ties_and_empty() -> None:
    assert oqpsk_demodulate(np.zeros(10), 4).tolist() == [0, 0, 0, 0]
    assert oqpsk_modulate([], 4).size == 0
    assert oqpsk_demodulate(np.zeros(0, np.complex128), 4).size == 0


@pytest.mark.parametrize("a", [1.7, 1.7e308, 1.7e-300])
def test_sums_past_the_doubles(a: float) -> None:
    re = np.array([1, 1, -1, -1, -1, -1, 0, 0, 0]) * a
    im = np.array([0, 0, 0, 1, 1, -1, -1, -1, -1]) * a
    assert oqpsk_demodulate(re + 1j * im, 6).tolist() == [1, 1]


# About 950 errors at 6 dB: 3 sigma is under 10 %.
def test_monte_carlo_is_qpsk_ber() -> None:
    sps, db = 4, 6.0
    bits = np.random.default_rng(81).integers(0, 2, 400000)
    y = awgn(oqpsk_modulate(bits, sps), db + 10 * np.log10(2), sps, seed=81, signal_power=1.0)
    ber = np.mean(oqpsk_demodulate(y, sps) != bits)
    assert ber == pytest.approx(qpsk_ber_theory(db), rel=0.12, abs=0)


def test_bad_arguments() -> None:
    for sps in (0, 1, 3):
        with pytest.raises(ValueError, match="samples_per_symbol"):
            oqpsk_modulate([0, 1], sps)
        with pytest.raises(ValueError, match="samples_per_symbol"):
            oqpsk_demodulate(np.ones(5), sps)
    with pytest.raises(ValueError, match="even"):
        oqpsk_modulate([0, 1, 1], 4)
    with pytest.raises(ValueError, match="0 or 1"):
        oqpsk_modulate([0, 2], 4)
    for size in (1, 2, 8):
        with pytest.raises(ValueError, match="whole number"):
            oqpsk_demodulate(np.ones(size), 4)
    with pytest.raises(ValueError, match="finite"):
        oqpsk_demodulate([1, 1, np.nan], 2)
    with pytest.raises(ValueError, match="one-dimensional"):
        oqpsk_demodulate(np.ones((3, 2)), 2)
