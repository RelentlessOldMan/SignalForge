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
