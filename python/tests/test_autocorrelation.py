"""Autocorrelation (conventions: Pulse shaping, Autocorrelation; ADR 0148)."""

from __future__ import annotations

import math

import numpy as np
import pytest

import signalforge as sf

RNG = np.random.default_rng(148)
X = RNG.standard_normal(40) + 1j * RNG.standard_normal(40)


def test_matches_a_direct_two_sided_sum() -> None:
    n = X.size
    lags = range(-n + 1, n)
    direct = np.array(
        [sum(X[i + k] * np.conj(X[i]) for i in range(max(0, -k), min(n, n - k))) for k in lags]
    )
    r = sf.autocorrelation(X, scaling="none")
    np.testing.assert_allclose(r, direct[n - 1 :], rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(np.conj(r[1:]), direct[n - 2 :: -1], rtol=1e-12, atol=1e-12)


def test_zero_lag_is_the_energy() -> None:
    assert sf.autocorrelation(X, 0, scaling="none")[0] == pytest.approx(np.sum(np.abs(X) ** 2))


def test_periodic_signal_peaks_at_its_period() -> None:
    x = np.tile(RNG.standard_normal(7), 20)
    r = sf.autocorrelation(x, 10, scaling="unbiased")
    assert int(np.argmax(r[1:])) + 1 == 7


def test_samples_near_the_largest_double_give_finite_lags() -> None:
    # ADR 0827: the products' sum passed the doubles before the 1/N
    b = 2.0**511
    assert list(sf.autocorrelation([1.5 * b, 1.5 * b])) == [1.125 * 2.0**1023, 1.125 * 2.0**1022]
    got = sf.autocorrelation([b * (1 + 1j), b * (1 - 1j)])
    assert list(got) == [2.0**1023, -(2.0**1022) * 1j]


def test_products_below_the_doubles_keep_their_digits() -> None:
    # ADR 0827: each product lost the digits below 2^-1074, though their sum is larger
    v = math.ldexp(1 + 2.0**-20, -520)
    got = sf.autocorrelation([v] * 64, 0, scaling="none")
    assert got[0] == math.ldexp(1 + 2.0**-19 + 2.0**-40, -1034)
