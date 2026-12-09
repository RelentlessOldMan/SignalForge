"""16-PSK map and demap (conventions: Bits and symbols, 16-PSK, Soft demapping; ADR 0782)."""

from __future__ import annotations

import math

import numpy as np
import pytest

from signalforge import psk8_demap_hard, psk16_demap_hard, psk16_demap_llr, psk16_map

ALL = ((np.arange(16)[:, None] >> np.arange(3, -1, -1)) & 1).astype(np.uint8).reshape(-1)


def test_unit_circle_positions_and_round_trip() -> None:
    z = psk16_map(ALL)
    assert z.dtype == np.complex128 and z.size == 16
    np.testing.assert_allclose(np.abs(z), 1.0, rtol=0, atol=1e-15)
    p = np.round(np.angle(z) / (np.pi / 8)).astype(int) % 16
    assert p.tolist() == [0, 1, 3, 2, 7, 6, 4, 5, 15, 14, 12, 13, 8, 9, 11, 10]
    assert np.array_equal(psk16_demap_hard(z), ALL)


def test_gray_neighbours_differ_in_one_bit() -> None:
    z = psk16_map(ALL)
    labels = ALL.reshape(16, 4)
    by_position = labels[np.argsort(np.round(np.angle(z) / (np.pi / 8)).astype(int) % 16)]
    for k in range(16):  # around the circle, the wrap from 15 to 0 too
        assert np.sum(by_position[k] != by_position[(k + 1) % 16]) == 1


def test_first_three_bits_are_8psk() -> None:
    # (p xor p >> 1) >> 1 is (p >> 1) xor (p >> 2): positions 2q and 2q + 1 carry 8-PSK's label of
    # q in their first three bits, so turned back by pi/16 each point decides it as 8-PSK
    turned = psk16_map(ALL) * np.exp(-1j * np.pi / 16)
    assert np.array_equal(psk8_demap_hard(turned), ALL.reshape(16, 4)[:, :3].reshape(-1))


def test_hard_decision_is_the_nearest_point() -> None:
    rng = np.random.default_rng(16)
    y = 0.8 * (rng.standard_normal(2000) + 1j * rng.standard_normal(2000))
    points = psk16_map(ALL)
    d = np.abs(y[:, None] - points[None, :])
    order = np.sort(d, axis=1)
    clear = order[:, 1] - order[:, 0] > 1e-9
    nearest = ALL.reshape(16, 4)[np.argmin(d, axis=1)]
    assert clear.sum() > 1990
    got = psk16_demap_hard(y).reshape(-1, 4)
    assert np.array_equal(got[clear], nearest[clear])


def test_angle_edges_and_signed_zeros() -> None:
    # 0 of either sign is angle 0 (+0 imaginary) or pi; -pi at negative I with -0 imaginary
    got = psk16_demap_hard([0j, complex(-0.0, 0.0), complex(-2.0, -0.0), complex(0.0, -1.0)])
    assert got.tolist() == [0, 0, 0, 0, 1, 1, 0, 0, 1, 1, 0, 0, 1, 0, 1, 0]
    e = math.pi / 16  # a sector edge: just inside each side
    inside = psk16_demap_hard([np.exp(1j * (e - 1e-9)), np.exp(1j * (e + 1e-9))])
    assert inside.tolist() == [0, 0, 0, 0, 0, 0, 0, 1]
    assert psk16_demap_hard(np.zeros(0)).dtype == np.uint8


def test_llr_sign_is_the_hard_decision_and_scales() -> None:
    rng = np.random.default_rng(4)
    y = 1.3 * (rng.standard_normal(500) + 1j * rng.standard_normal(500))
    llr = psk16_demap_llr(y, 0.1)
    assert llr.shape == (2000,)
    away = np.abs(llr) > 1e-9
    assert np.array_equal((llr < 0)[away], psk16_demap_hard(y)[away] == 1)
    np.testing.assert_allclose(psk16_demap_llr(y, 0.2), llr / 2, rtol=1e-15, atol=0)


def test_within_the_bound_of_the_exact_llr() -> None:
    rng = np.random.default_rng(9)
    n0 = 0.05
    y = 0.8 * (rng.standard_normal(300) + 1j * rng.standard_normal(300))
    points = psk16_map(ALL)
    metric = -(np.abs(y[:, None] - points[None, :]) ** 2) / n0
    labels = np.arange(16)
    exact = np.empty((y.size, 4))
    for i in range(4):
        one = ((labels >> (3 - i)) & 1) == 1
        exact[:, i] = np.logaddexp.reduce(metric[:, ~one], axis=1) - np.logaddexp.reduce(
            metric[:, one], axis=1
        )
    diff = np.abs(psk16_demap_llr(y, n0) - exact.reshape(-1))
    assert diff.max() <= math.log(8) + 1e-9


def test_ser_matches_the_nearest_neighbour_bound() -> None:
    # high SNR: Ps tends to 2 Q(sqrt(2 Es/N0) sin(pi/16)) = erfc(sqrt(Es/N0) sin(pi/16))
    rng = np.random.default_rng(160)
    n, es = 200_000, 10**1.8
    bits = rng.integers(0, 2, 4 * n).astype(np.uint8)
    sigma = math.sqrt(1 / es / 2)
    y = psk16_map(bits) + sigma * (rng.standard_normal(n) + 1j * rng.standard_normal(n))
    ser = np.mean(np.any(psk16_demap_hard(y).reshape(n, 4) != bits.reshape(n, 4), axis=1))
    ps = math.erfc(math.sqrt(es) * math.sin(math.pi / 16))
    assert ser == pytest.approx(ps, rel=0.05, abs=0)


def test_bad_arguments() -> None:
    with pytest.raises(ValueError, match="multiple of 4"):
        psk16_map([0, 1, 1])
    with pytest.raises(ValueError, match="0 or 1"):
        psk16_map([0, 0, 2, 0])
    with pytest.raises(ValueError, match="NaN"):
        psk16_demap_hard([1.0, complex(0.0, math.nan)])
    with pytest.raises(ValueError, match="one-dimensional"):
        psk16_demap_hard(np.ones((2, 2)))
    with pytest.raises(ValueError, match="finite"):
        psk16_demap_llr([math.inf], 1.0)
    for n0 in (0.0, -1.0, math.inf, math.nan):
        with pytest.raises(ValueError, match="noise_variance"):
            psk16_demap_llr([1.0], n0)
