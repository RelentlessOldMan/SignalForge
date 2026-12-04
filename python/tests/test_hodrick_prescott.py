"""Hodrick-Prescott trend (ADR 0710)."""

from __future__ import annotations

import math
from fractions import Fraction

import numpy as np
import pytest

import signalforge as sf


def exact(x: list[float], lam: float) -> list[float]:
    # (I + lam D^T D) t = x, D the second difference, solved in rationals
    n = len(x)
    f = Fraction(lam)
    m = [[Fraction(int(i == j)) for j in range(n)] for i in range(n)]
    for k in range(n - 2):
        d = {k: 1, k + 1: -2, k + 2: 1}
        for i, a in d.items():
            for j, b in d.items():
                m[i][j] += f * a * b
    rhs = [Fraction(v) for v in x]
    for col in range(n):
        for r in range(col + 1, n):
            g = m[r][col] / m[col][col]
            if g:
                m[r] = [p - g * q for p, q in zip(m[r], m[col], strict=True)]
                rhs[r] -= g * rhs[col]
    t = [Fraction(0)] * n
    for i in range(n - 1, -1, -1):
        t[i] = (rhs[i] - sum((m[i][j] * t[j] for j in range(i + 1, n)), Fraction(0))) / m[i][i]
    return [float(v) for v in t]


@pytest.mark.parametrize("lam", [1e-3, 0.5, 1.0, 1.0000001, 1600.0, 129600.0, 1e8, 1e12])
def test_matches_the_exact_solve(lam: float) -> None:
    rng = np.random.default_rng(710)
    x = list(rng.normal(size=30) + 0.1 * np.arange(30))
    want = exact(x, lam)
    np.testing.assert_allclose(sf.hodrick_prescott(x, lam), want, rtol=0, atol=1e-13)


def test_keeps_the_sum_and_the_line() -> None:
    # 1^T D^T = 0 and t^T D^T D = 0 for a line, so the cycle sums to 0 and has no linear part
    rng = np.random.default_rng(7)
    x = rng.normal(size=200)
    c = x - sf.hodrick_prescott(x, 1600.0)
    k = np.arange(200.0)
    assert abs(c.sum()) < 1e-12
    assert abs(c @ k) < 1e-9


def test_large_smoothing_tends_to_the_least_squares_line() -> None:
    rng = np.random.default_rng(3)
    x = rng.normal(size=40)
    k = np.arange(40.0)
    line = np.polyval(np.polyfit(k, x, 1), k)
    np.testing.assert_allclose(sf.hodrick_prescott(x, 1e15), line, rtol=0, atol=1e-8)


@pytest.mark.parametrize("shift", [1000, -1000, -1070])
def test_scales_with_the_samples(shift: int) -> None:
    x = np.array([2.0, 3.5, 2.5, 4.0, 3.75, 5.0, 4.5])
    plain = sf.hodrick_prescott(x, 3.0)
    scaled = sf.hodrick_prescott(np.ldexp(x, shift), 3.0)
    np.testing.assert_array_equal(scaled, np.ldexp(plain, shift))


def test_zeros_and_short_inputs_come_back() -> None:
    np.testing.assert_array_equal(sf.hodrick_prescott(np.zeros(5), 10.0), np.zeros(5))
    np.testing.assert_array_equal(sf.hodrick_prescott([1, 4], 10.0), [1.0, 4.0])
    out = sf.hodrick_prescott([1, 4, 2], 0)
    assert out.dtype == np.float64
    np.testing.assert_array_equal(out, [1.0, 4.0, 2.0])


@pytest.mark.parametrize(
    ("samples", "lam"),
    [
        ([1.0, 2.0, 3.0], -1.0),
        ([1.0, 2.0, 3.0], math.nan),
        ([1.0, 2.0, 3.0], math.inf),
        ([1.0, 2.0, 3.0], True),
        ([], 1.0),
        ([1.0, math.nan, 3.0], 1.0),
        ([1.0, -math.inf, 3.0], 1.0),
        ([1.0, 2.0j, 3.0], 1.0),
        ([[1.0, 2.0, 3.0]], 1.0),
    ],
)
def test_bad_arguments_raise(samples: list[complex], lam: float) -> None:
    with pytest.raises(ValueError):
        sf.hodrick_prescott(samples, lam)


def test_a_trend_beyond_the_doubles_raises() -> None:
    # at lam = 1e300 the trend of (0, 0, a, a) is its least-squares line to far below rounding,
    # -a/10 + 2a k/5, which is 1.1a at k = 3: past the largest double for a = 1.7e308, not for
    # a = 1.6e308 (ADR 0725)
    a = 1.6e308
    t = sf.hodrick_prescott([0.0, 0.0, a, a], 1e300)
    np.testing.assert_allclose(t, [-0.1 * a, 0.3 * a, 0.7 * a, 1.1 * a], rtol=1e-15)
    with pytest.raises(ValueError, match="exceeds"):
        sf.hodrick_prescott([0.0, 0.0, 1.7e308, 1.7e308], 1e300)
