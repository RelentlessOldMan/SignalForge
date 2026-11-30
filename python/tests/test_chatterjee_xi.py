"""Chatterjee's xi (ADR 0376)."""

from __future__ import annotations

import numpy as np
import pytest

import signalforge as sf


def test_reaches_the_top_for_a_monotone_pair() -> None:
    x = np.random.default_rng(96).standard_normal(99)
    assert sf.chatterjee_xi(x, np.exp(x)) == pytest.approx(1 - 3 / 100, abs=1e-15)


def test_sees_a_function_of_any_shape() -> None:
    x = np.random.default_rng(97).uniform(-1, 1, 1000)
    assert sf.chatterjee_xi(x, np.cos(6 * x)) > 0.95
    assert abs(sf.pearson_correlation(x, np.cos(6 * x))) < 0.2


def test_is_near_zero_for_independent_records() -> None:
    rng = np.random.default_rng(98)
    assert abs(sf.chatterjee_xi(rng.standard_normal(2000), rng.standard_normal(2000))) < 0.1


def test_rejects_a_constant_y() -> None:
    with pytest.raises(ValueError):
        sf.chatterjee_xi([1.0, 2.0, 3.0], [1.0, 1.0, 1.0])


@pytest.mark.parametrize("n", [2_500_000, 4_000_000])
def test_same_order_past_two_to_the_sixty_three(n: int) -> None:
    # y in x's order without ties: sum |r_{i+1} - r_i| = n - 1 and sum l(n - l) = (n^3 - n)/6,
    # past 2^63 at 4 000 000; each side of the ratio is rounded to a double once (ADR 0644)
    x = np.arange(n, dtype=float)
    expected = 1 - float(n * (n - 1)) / float(2 * ((n**3 - n) // 6))
    assert sf.chatterjee_xi(x, x) == expected


@pytest.mark.parametrize("n", [300_007, 2_800_000])
def test_zigzag_past_two_to_the_sixty_three(n: int) -> None:
    # y ranks 1, n, 2, n - 1, ... in x's order: sum |r_{i+1} - r_i| = n(n - 1)/2, so N times it
    # passes 2^63 at 2 800 000; at 300 007 the exact ratio rounds to another double (ADR 0644)
    i = np.arange(n)
    y = np.where(i % 2 == 0, i // 2, n - 1 - i // 2).astype(float)
    s, t = n * (n - 1) // 2, (n**3 - n) // 6
    expected = 1 - float(n * s) / float(2 * t)
    if n == 300_007:
        assert 1 - (n * s) / (2 * t) != expected
    assert sf.chatterjee_xi(i.astype(float), y) == expected
