"""Whittaker-Eilers smoother (ADR 0715)."""

from __future__ import annotations

import math
from fractions import Fraction

import numpy as np
import pytest

import signalforge as sf


def exact(x: list[float], lam: float, d: int) -> list[float]:
    # (I + lam D^T D) t = x, D the difference of order d, solved in rationals
    n = len(x)
    f = Fraction(lam)
    row = {j: (-1) ** (d - j) * math.comb(d, j) for j in range(d + 1)}
    m = [[Fraction(int(i == j)) for j in range(n)] for i in range(n)]
    for k in range(n - d):
        for i, a in row.items():
            for j, b in row.items():
                m[k + i][k + j] += f * a * b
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


@pytest.mark.parametrize("order", [1, 2, 3, 4, 5, 6])
@pytest.mark.parametrize("lam", [1e-3, 0.75, 1.0, 1.5, 1e3])
def test_matches_the_exact_solve(order: int, lam: float) -> None:
    rng = np.random.default_rng(715)
    x = list(rng.normal(size=25) + 0.1 * np.arange(25))
    got = sf.whittaker_eilers(x, lam, order=order)
    np.testing.assert_allclose(got, exact(x, lam, order), rtol=0, atol=1e-14 * 10.0**order)


@pytest.mark.parametrize("order", [1, 2, 3, 4, 5, 6])
def test_keeps_polynomials_below_the_order(order: int) -> None:
    # D_d of a polynomial of degree d - 1 is 0, so integer samples come back exactly
    k = np.arange(20.0)
    x = np.polyval(np.arange(1.0, order + 1.0) * [(-1) ** j for j in range(order)], k)
    np.testing.assert_array_equal(sf.whittaker_eilers(x, 1e6, order=order), x)


def test_cycle_has_no_moments_below_the_order() -> None:
    # k^p D_d^T = 0 for p < d, so the cycle x - t is orthogonal to 1, k and k^2 at order 3
    rng = np.random.default_rng(5)
    x = rng.normal(size=100)
    c = x - sf.whittaker_eilers(x, 50.0, order=3)
    k = np.arange(100.0) / 100
    for p in range(3):
        assert abs(c @ k**p) < 1e-11


def test_order_two_is_hodrick_prescott() -> None:
    rng = np.random.default_rng(2)
    x = rng.normal(size=50)
    for lam in (0.25, 1.0, 1600.0):
        hp = sf.hodrick_prescott(x, lam)
        np.testing.assert_array_equal(sf.whittaker_eilers(x, lam), hp)
        np.testing.assert_array_equal(sf.whittaker_eilers(x, lam, order=2), hp)


@pytest.mark.parametrize("shift", [1000, -1000, -1070])
def test_scales_with_the_samples(shift: int) -> None:
    x = np.array([2.0, 3.5, 2.5, 4.0, 3.75, 5.0, 4.5, 3.0])
    plain = sf.whittaker_eilers(x, 3.0, order=4)
    scaled = sf.whittaker_eilers(np.ldexp(x, shift), 3.0, order=4)
    np.testing.assert_array_equal(scaled, np.ldexp(plain, shift))


def test_short_inputs_and_no_smoothing_come_back() -> None:
    np.testing.assert_array_equal(sf.whittaker_eilers([1, 4, 2], 10.0, order=3), [1.0, 4.0, 2.0])
    np.testing.assert_array_equal(sf.whittaker_eilers([1, 4, 2, 5], 0.0, order=1), [1, 4, 2, 5])
    np.testing.assert_array_equal(sf.whittaker_eilers(np.zeros(6), 9.0, order=5), np.zeros(6))
    assert sf.whittaker_eilers([1, 4], 0.0, order=1).dtype == np.float64


@pytest.mark.parametrize(
    ("samples", "lam", "order"),
    [
        ([1.0, 2.0, 3.0], 1.0, 0),
        ([1.0, 2.0, 3.0], 1.0, 7),
        ([1.0, 2.0, 3.0], 1.0, 2.5),
        ([1.0, 2.0, 3.0], 1.0, True),
        ([1.0, 2.0, 3.0], -1.0, 1),
        ([1.0, 2.0, 3.0], math.nan, 1),
        ([1.0, 2.0, 3.0], math.inf, 1),
        ([], 1.0, 1),
        ([1.0, math.nan, 3.0], 1.0, 1),
        ([1.0, 2.0j, 3.0], 1.0, 1),
        ([[1.0, 2.0, 3.0]], 1.0, 1),
    ],
)
def test_bad_arguments_raise(samples: list[complex], lam: float, order: int) -> None:
    with pytest.raises(ValueError):
        sf.whittaker_eilers(samples, lam, order=order)


def exact_weighted(x: list[float], w: list[float], lam: float, d: int) -> list[float]:
    # (W + lam D^T D) t = W x, solved in rationals
    n = len(x)
    f = Fraction(lam)
    row = {j: (-1) ** (d - j) * math.comb(d, j) for j in range(d + 1)}
    m = [[Fraction(w[i]) if i == j else Fraction(0) for j in range(n)] for i in range(n)]
    for k in range(n - d):
        for i, a in row.items():
            for j, b in row.items():
                m[k + i][k + j] += f * a * b
    rhs = [Fraction(w[i]) * Fraction(x[i]) for i in range(n)]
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


def test_weighted_hand_example() -> None:
    # d = 1, lam = 1, the middle sample a gap: tridiag(-1, 2, -1) t = (0, 0, 1), t = (1, 2, 3)/4
    t = sf.whittaker_eilers([0.0, 5.0, 1.0], 1.0, order=1, weights=[1.0, 0.0, 1.0])
    np.testing.assert_allclose(t, [0.25, 0.5, 0.75], rtol=1e-15)


@pytest.mark.parametrize("order", [1, 2, 3, 4])
@pytest.mark.parametrize("lam", [1e-3, 0.75, 1.0, 1.5, 1e3])
def test_weighted_matches_the_exact_solve(order: int, lam: float) -> None:
    rng = np.random.default_rng(720)
    x = rng.normal(size=20).tolist()
    w = rng.uniform(0.0, 2.0, size=20)
    w[[3, 4, 11]] = 0.0
    t = sf.whittaker_eilers(x, lam, order=order, weights=w)
    np.testing.assert_allclose(t, exact_weighted(x, w.tolist(), lam, order), rtol=0, atol=1e-11)


def test_unit_weights_match_the_unweighted_smoother() -> None:
    x = np.random.default_rng(3).normal(size=30)
    t = sf.whittaker_eilers(x, 100.0, order=3, weights=np.ones(30))
    np.testing.assert_allclose(t, sf.whittaker_eilers(x, 100.0, order=3), rtol=0, atol=1e-12)


def test_a_gap_sample_is_ignored() -> None:
    x = [1.0, 3.0, -2.0, 0.5, 2.5, -1.0, 0.25]
    w = [1.0, 1.0, 0.0, 2.0, 1.0, 0.5, 1.0]
    t = sf.whittaker_eilers(x, 10.0, order=2, weights=w)
    x[2] = 1.75
    assert np.array_equal(t, sf.whittaker_eilers(x, 10.0, order=2, weights=w))


def test_a_line_fills_the_gaps() -> None:
    # D2 of a line is 0, so the trend is the line, at the gaps too; to rounding, as the direct
    # solve does not cancel D2 exactly as the cycle form does
    x = [2.0 + 3.0 * k for k in range(12)]
    w = [1.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0]
    gaps = [99.0 if v == 0 else s for s, v in zip(x, w, strict=True)]
    np.testing.assert_allclose(sf.whittaker_eilers(gaps, 100.0, weights=w), x, rtol=1e-13)


def test_weighted_scales_with_the_samples() -> None:
    x = [2.0, 3.5, 2.5, 4.0, 3.75, 5.0, 4.5]
    w = [1.0, 0.5, 0.0, 2.0, 1.0, 0.0, 1.0]
    t = sf.whittaker_eilers(x, 3.0, order=2, weights=w)
    for k in (1000, -1000):
        big = sf.whittaker_eilers([math.ldexp(v, k) for v in x], 3.0, order=2, weights=w)
        assert np.array_equal(big, np.ldexp(t, k))


def test_weighted_without_smoothing_returns_the_samples() -> None:
    x = [1.0, 2.0, 4.0]
    assert sf.whittaker_eilers(x, 0.0, weights=[0.0, 0.0, 0.0]).tolist() == x


@pytest.mark.parametrize(
    ("weights", "lam"), [([5e-324] * 6, 1e10), ([1e-200] * 6, 1.0), ([1.0, 1.0, 0, 0, 0, 0], 1e300)]
)
def test_weights_lost_against_the_smoothing_raise(weights: list[float], lam: float) -> None:
    # w is absorbed into lam D^T D in doubles, so the solved matrix is singular (ADR 0720)
    with pytest.raises(ValueError, match="singular"):
        sf.whittaker_eilers([1.0, 2.0, 0.5, 3.0, 2.5, 1.0], lam, weights=weights)


@pytest.mark.parametrize(
    "weights",
    [
        [1.0, 1.0, 1.0],
        [1.0, 1.0, 1.0, 1.0, 1.0],
        [1.0, -1.0, 1.0, 1.0],
        [1.0, math.nan, 1.0, 1.0],
        [1.0, math.inf, 1.0, 1.0],
        [1.0, 1j, 1.0, 1.0],
        [0.0, 0.0, 0.0, 3.0],
        [[1.0, 1.0, 1.0, 1.0]],
    ],
)
def test_rejects_bad_weights(weights: list[object]) -> None:
    with pytest.raises(ValueError):
        sf.whittaker_eilers([1.0, 2.0, 0.0, 3.0], 1.0, order=2, weights=weights)  # type: ignore[arg-type]
