"""The LOWESS span from a fraction of the samples (ADR 0748)."""

from __future__ import annotations

import math
from fractions import Fraction

import numpy as np
import pytest

import signalforge as sf


@pytest.mark.parametrize(
    ("fraction", "length", "want"),
    [
        (0.3, 10, 3),  # the double 0.3 is below 0.3: 2.99999999999999988898 + 2^-23 floors to 3
        (0.7, 10, 7),  # 0.7 is below too: 6.99999999999999955591
        (2 / 3, 9, 6),  # 5.99999999999999966693
        (0.25, 10, 2),  # exactly 2.5: floor 2
        (0.5, 7, 3),  # 3.5: 3
        (1.0, 10, 10),
        (0.01, 10, 2),  # 0.1 floors to 0, raised to 2
        (5e-324, 2, 2),
        (1.0, 2, 2),
        (0.999, 1000, 999),  # 998.99999999999999911
        (0.1, 2**31 - 1, 214748364),  # 214748364.7: floor
    ],
)
def test_hand_cases(fraction: float, length: int, want: int) -> None:
    assert sf.lowess_span(fraction, length) == want


def test_the_allowance_is_two_to_the_minus_23() -> None:
    # fraction n just below an integer by less than 2^-23 counts as it; by more, it does not
    n = 1 << 20
    below = (3 * n - 1) / (4 * n)  # fraction n = 3n/4 - 1/4: far from the allowance
    assert sf.lowess_span(below, n) == math.floor(Fraction(below) * n)
    near = 0.75 - 2.0**-45  # fraction n = 3n/4 - 2^-25: within the allowance
    assert sf.lowess_span(near, n) == 3 * n // 4
    far = 0.75 - 2.0**-42  # 3n/4 - 2^-22: beyond it
    assert sf.lowess_span(far, n) == 3 * n // 4 - 1
    edge = 0.75 - 2.0**-43  # 3n/4 - 2^-23: exactly the allowance, counts
    assert sf.lowess_span(edge, n) == 3 * n // 4


def test_matches_the_exact_rule_on_random_fractions() -> None:
    rng = np.random.default_rng(748)
    for _ in range(2000):
        f = float(rng.uniform(0, 1)) or 0.5
        n = int(rng.integers(2, 10**6))
        want = min(max(math.floor(Fraction(f) * n + Fraction(1, 1 << 23)), 2), n)
        assert sf.lowess_span(f, n) == want


def test_feeds_lowess() -> None:
    x = np.sin(np.arange(20) / 3.0)
    np.testing.assert_array_equal(sf.lowess(x, sf.lowess_span(0.3, 20)), sf.lowess(x, 6))


@pytest.mark.parametrize("fraction", [0.0, -0.1, 1.0000000000000002, 2.0, math.nan, math.inf, True])
def test_rejects_a_bad_fraction(fraction: float) -> None:
    with pytest.raises(ValueError, match="fraction"):
        sf.lowess_span(fraction, 10)


@pytest.mark.parametrize("length", [0, 1, -3, 2.0, True])
def test_rejects_a_bad_length(length: int) -> None:
    with pytest.raises(ValueError, match="length"):
        sf.lowess_span(0.5, length)
