"""OFDM modulate and demodulate (conventions: Bits and symbols, OFDM; ADR 0060)."""

from __future__ import annotations

import numpy as np
import pytest

from signalforge import multipath, ofdm_demodulate, ofdm_modulate, qpsk_map

RNG = np.random.default_rng(60)
USED = [k for k in range(-26, 27) if k != 0]  # a 64-point plan with DC and guard bands empty


def _qpsk(n: int) -> np.ndarray:
    return qpsk_map(RNG.integers(0, 2, 2 * n))


def test_near_the_largest_double() -> None:
    a = 1e308
    x = ofdm_modulate([a, a, 0, 0], 4, 0)
    assert np.allclose(x / a, [1, -0.5 - 0.5j, 0, -0.5 + 0.5j], rtol=0, atol=1e-15)
    y = ofdm_demodulate([a, a, 0, 0], 4, 0)
    assert np.allclose(y / a, [0, 0.5 + 0.5j, 1, 0.5 - 0.5j], rtol=0, atol=1e-15)
    # 16 equal symbols at 2^1021: the block's sum passes the doubles, its samples do not
    big = qpsk_map(np.arange(64) % 2) * 2.0**1021
    back = ofdm_demodulate(ofdm_modulate(big, 16, 4), 16, 4)
    assert np.allclose(back / 2.0**1021, big / 2.0**1021, rtol=0, atol=1e-14)
    m = np.finfo(np.float64).max
    with pytest.raises(ValueError, match="past the doubles"):
        ofdm_modulate([m, m, m, m], 4, 0)
    with pytest.raises(ValueError, match="past the doubles"):
        ofdm_demodulate([m, m, m, m], 4, 0)


def test_round_trip_and_length() -> None:
    s = _qpsk(10 * len(USED))
    x = ofdm_modulate(s, 64, 16, USED)
    assert x.size == 10 * 80
    assert np.allclose(ofdm_demodulate(x, 64, 16, USED), s, atol=1e-12)


def test_energy_is_kept() -> None:
    s = _qpsk(4 * len(USED))
    x = ofdm_modulate(s, 64, 0, USED)
    assert np.isclose(np.sum(np.abs(x) ** 2), np.sum(np.abs(s) ** 2), rtol=1e-12)
    # mean sample power is the symbol energy times U/N
    assert np.isclose(np.mean(np.abs(x) ** 2), len(USED) / 64, rtol=1e-12)


def test_prefix_is_the_block_tail() -> None:
    x = ofdm_modulate(_qpsk(3 * len(USED)), 64, 16, USED).reshape(3, 80)
    assert np.array_equal(x[:, :16], x[:, 64:])


def test_multipath_within_the_prefix_is_one_gain_per_subcarrier() -> None:
    delays, gains = [0, 3, 9], np.array([1.0, 0.4 - 0.3j, 0.15j])
    s = _qpsk(6 * len(USED))
    y = multipath(ofdm_modulate(s, 64, 16, USED), delays, gains)
    k = np.array(USED)
    h = np.array([np.sum(gains * np.exp(-2j * np.pi * kk * np.array(delays) / 64)) for kk in k])
    r = ofdm_demodulate(y, 64, 16, USED).reshape(6, -1)
    # the first block sees zeros before it, which the prefix also absorbs
    assert np.allclose(r, s.reshape(6, -1) * h, atol=1e-12)


def test_default_subcarriers_are_all_ascending() -> None:
    s = _qpsk(8)
    assert np.allclose(ofdm_modulate(s, 8, 2), ofdm_modulate(s, 8, 2, list(range(-4, 4))))


@pytest.mark.parametrize(
    "subcarriers", [[0.5, 1.0], [True, False], np.zeros((1, 2), dtype=int), ["0", "1"]]
)
def test_rejects_subcarriers_that_are_not_integers(subcarriers: object) -> None:
    with pytest.raises(ValueError):
        ofdm_modulate([1, 1], 4, 0, subcarriers)  # type: ignore[arg-type]


@pytest.mark.parametrize("nfft", [2.0, True, -1])
def test_rejects_bad_nfft(nfft: object) -> None:
    with pytest.raises(ValueError):
        ofdm_modulate([1, 1], nfft, 0)  # type: ignore[arg-type]


def test_rejects_non_numeric_symbols() -> None:
    with pytest.raises(ValueError):
        ofdm_modulate(["a", "b"], 2, 0)
    with pytest.raises(ValueError):
        ofdm_demodulate([[1, 2]], 2, 0)


def test_object_arrays_of_numbers_are_symbols_and_samples() -> None:
    # as every other sample input: numbers.Number values, not bools (ADR 0986)
    s = np.array([1 + 1j, -1, 2, 0.5j], dtype=object)
    x = ofdm_modulate(s, 4, 1)
    np.testing.assert_array_equal(x, ofdm_modulate(s.astype(complex), 4, 1))
    np.testing.assert_array_equal(ofdm_demodulate(x.astype(object), 4, 1), ofdm_demodulate(x, 4, 1))
    for bad in (np.array([True, False, True, True]), np.array([1, "a", 2, 3], dtype=object)):
        with pytest.raises(ValueError, match="must be numbers"):
            ofdm_modulate(bad, 4, 1)
        with pytest.raises(ValueError, match="must be numbers"):
            ofdm_demodulate(np.concatenate([bad, bad[:1]]), 4, 1)
