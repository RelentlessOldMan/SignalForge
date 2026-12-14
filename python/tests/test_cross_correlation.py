"""Cross-correlation (conventions: Cross-correlation; ADR 0190)."""

from __future__ import annotations

import math

import numpy as np

import signalforge as sf


def test_it_is_numpy_correlate_full() -> None:
    rng = np.random.default_rng(35)
    x = rng.standard_normal(9) + 1j * rng.standard_normal(9)
    y = rng.standard_normal(4) + 1j * rng.standard_normal(4)
    assert np.allclose(sf.cross_correlation(x, y), np.correlate(x, y, "full"))


def test_lags_from_zero_are_the_unscaled_autocorrelation() -> None:
    x = np.random.default_rng(36).standard_normal(12)
    r = sf.cross_correlation(x, x)
    assert np.allclose(r[11:], sf.autocorrelation(x, scaling="none"))


def test_cancelling_products_near_the_largest_double_give_finite_lags() -> None:
    # ADR 0832: (1 + z)^2 (1 - z)^2 = (1 - z^2)^2, so the products 4 a^2 passed the doubles though
    # every lag is at most 2 a^2
    a = 1.25 * 2.0**511
    s = a * a
    for c in (1.0, 2.0**489, 2.0**-489):  # both large, or only x, or only y
        x, y = [a * c, 2 * a * c, a * c], [a / c, -2 * a / c, a / c]
        assert list(sf.cross_correlation(x, y)) == [s, 0, -2 * s, 0, s]
        got = sf.cross_correlation(x, [1j * v for v in y])
        assert list(got) == [-1j * s, 0, 2j * s, 0, -1j * s]


def test_products_below_the_doubles_keep_their_digits() -> None:
    # ADR 0832: each product lost the digits below 2^-1074, though their sum is larger
    v = math.ldexp(1 + 2.0**-20, -520)
    got = sf.cross_correlation([v] * 64, [v] * 64)
    assert got[63] == math.ldexp(1 + 2.0**-19 + 2.0**-40, -1034)
