"""Whittaker-Eilers smoother (ADRs 0715 and 0739)."""

from __future__ import annotations

import math
import sys
import time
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


@pytest.mark.parametrize("order", [1, 2, 3, 4, 5, 6, 8, 10])
@pytest.mark.parametrize("lam", [1e-3, 0.75, 1.0, 1.5, 1e3])
def test_matches_the_exact_solve(order: int, lam: float) -> None:
    rng = np.random.default_rng(715)
    x = list(rng.normal(size=25) + 0.1 * np.arange(25))
    got = sf.whittaker_eilers(x, lam, order=order)
    np.testing.assert_allclose(
        got, exact(x, lam, order), rtol=0, atol=1e-14 * 10.0 ** min(order, 6)
    )


@pytest.mark.parametrize("order", [1, 2, 3, 4, 5, 6, 7, 10])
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
        ([1.0, 2.0, 3.0], 1.0, 11),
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


@pytest.mark.parametrize("order", [1, 2, 3, 4, 5, 6, 7, 8, 9, 10])
@pytest.mark.parametrize("lam", [1e-3, 0.75, 1.0, 1.5, 1e3])
def test_weighted_matches_the_exact_solve(order: int, lam: float) -> None:
    rng = np.random.default_rng(720)
    x = rng.normal(size=20).tolist()
    w = rng.uniform(0.0, 2.0, size=20)
    w[[3, 4, 11]] = 0.0
    t = sf.whittaker_eilers(x, lam, order=order, weights=w)
    np.testing.assert_allclose(t, exact_weighted(x, w.tolist(), lam, order), rtol=0, atol=1e-11)


def sherman_morrison(x: list[float], w: list[float], lam: float, d: int) -> list[float]:
    # n = d + 1: D_d is one row delta of signed binomials, so (W + lam delta delta^T) t = W x
    # gives t = x - lam W^-1 delta (delta^T x) / (1 + lam delta^T W^-1 delta), in rationals
    delta = [Fraction((-1) ** (d - k) * math.comb(d, k)) for k in range(d + 1)]
    xs, ws, f = [Fraction(v) for v in x], [Fraction(v) for v in w], Fraction(lam)
    dx = sum(c * v for c, v in zip(delta, xs, strict=True))
    q = 1 + f * sum(c * c / v for c, v in zip(delta, ws, strict=True))
    return [float(v - f * c / u * dx / q) for v, c, u in zip(xs, delta, ws, strict=True)]


SM_X = [0.3, -0.7, 1.1, 0.4, -0.9, 0.2, 0.8, -0.6, 0.5, 1.3, -0.1]
SM_W = [1.0, 0.5, 2.0, 0.25, 1.5, 3.0, 0.75, 1.25, 0.4, 2.5, 0.6]


@pytest.mark.parametrize("order", [7, 8, 10])
@pytest.mark.parametrize("lam", [0.5, 1.0, 1e3, 1e12])
@pytest.mark.parametrize("weighted", [False, True])
def test_one_more_sample_than_the_order_is_sherman_morrison(
    order: int, lam: float, weighted: bool
) -> None:
    # a closed form for any order, independent of the solver (review of ADR 0739)
    x = SM_X[: order + 1]
    w = SM_W[: order + 1] if weighted else [1.0] * (order + 1)
    t = sf.whittaker_eilers(x, lam, order=order, weights=w if weighted else None)
    np.testing.assert_allclose(t, sherman_morrison(x, w, lam, order), rtol=0, atol=1e-13)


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


def test_huge_smoothing_against_two_weights_gives_their_line() -> None:
    # lam/w = 1e300: the trend is the line through the two weighted samples, 1 + k (ADR 0721)
    t = sf.whittaker_eilers([1.0, 2.0, 0.5, 3.0, 2.5, 1.0], 1e300, weights=[1, 1, 0, 0, 0, 0])
    np.testing.assert_allclose(t, [1.0, 2.0, 3.0, 4.0, 5.0, 6.0], rtol=1e-14)


@pytest.mark.parametrize(("w", "lam"), [(5e-324, 1e10), (1e-200, 1.0), (1.0, 1e200)])
def test_huge_smoothing_against_the_weights_gives_the_least_squares_line(
    w: float, lam: float
) -> None:
    # lam/w at least 1e200, where W + lam D^T D is singular in doubles but the least-squares
    # form is not: the trend is the least-squares line, to far below rounding (ADR 0721)
    x = [1.0, 2.0, 0.5, 3.0, 2.5, 1.0]
    line = np.polyval(np.polyfit(np.arange(6.0), x, 1), np.arange(6.0))
    t = sf.whittaker_eilers(x, lam, weights=[w] * 6)
    np.testing.assert_allclose(t, line, rtol=0, atol=1e-14)


def test_order_one_at_huge_smoothing_gives_the_mean() -> None:
    # order 1 starts R's rows with -1; against sqrt(w/lam) near 1e-167 the trend is the mean
    t = sf.whittaker_eilers([1.0, 2.0, 0.5, 3.0, 2.5, 1.0], 1e10, order=1, weights=[5e-324] * 6)
    np.testing.assert_allclose(t, [5 / 3] * 6, rtol=1e-14)


def test_order_four_at_huge_smoothing_matches_the_exact_solve() -> None:
    rng = np.random.default_rng(721)
    x = rng.normal(size=20).tolist()
    w = np.ones(20)
    w[[3, 4, 11]] = 0.0
    t = sf.whittaker_eilers(x, 1e12, order=4, weights=w)
    np.testing.assert_allclose(t, exact_weighted(x, w.tolist(), 1e12, 4), rtol=0, atol=1e-11)


def test_subnormal_square_root_ratios_keep_their_digits() -> None:
    # sqrt(w/lam) near 2^-1049, below the normal doubles: the trend is the weighted mean 37/21 to
    # far below rounding, where the unscaled solve lost 8 digits (ADR 0724)
    x = [1.0, 2.0, 0.5, 3.0, 2.5, 1.0]
    w = [5e-324 * k for k in range(1, 7)]
    t = sf.whittaker_eilers(x, 1.7976931348623157e308, order=1, weights=w)
    np.testing.assert_allclose(t, [37 / 21] * 6, rtol=1e-15)


@pytest.mark.parametrize("order", [2, 3])
def test_extrapolating_from_subnormal_square_root_ratios(order: int) -> None:
    # only the last d weights above 0, 5e-324 against lam near 2^1024: the trend is the polynomial
    # through those samples, extrapolated back over 40 (ADR 0724)
    x = np.random.default_rng(724).normal(size=40).tolist()
    w = [0.0] * (40 - order) + [5e-324] * order
    exact = exact_weighted(x, w, 1.7976931348623157e308, order)
    t = sf.whittaker_eilers(x, 1.7976931348623157e308, order=order, weights=w)
    np.testing.assert_allclose(t, exact, rtol=0, atol=1e-13 * max(map(abs, exact)))


def test_weighted_cost_is_linear_in_the_length() -> None:
    # each row is rotated through at most d + 1 columns of R, so 40000 samples take well under a
    # second; a solve whose rows run on to the last column takes minutes (ADR 0723)
    x = np.random.default_rng(723).normal(size=40000)
    start = time.perf_counter()
    t = sf.whittaker_eilers(x, 100.0, weights=np.ones(40000))
    assert time.perf_counter() - start < 30.0
    np.testing.assert_allclose(t, sf.whittaker_eilers(x, 100.0), rtol=0, atol=1e-12)


def test_an_unweighted_trend_beyond_the_doubles_raises() -> None:
    # at lam = 1e300 the order-3 trend of (0, 0, 0, a, a) is its least-squares quadratic,
    # (a/35)(-2, 1, 9, 22, 40) to far below rounding, which ends at 8a/7: scaled so that end is
    # 5% past the largest double it raises, 5% below it does not (ADR 0725)
    x = [0.0, 0.0, 0.0, 1.0, 1.0]
    lead = exact(x, 1e300, 3)
    a = sys.float_info.max / max(map(abs, lead))
    with pytest.raises(ValueError, match="exceeds"):
        sf.whittaker_eilers([v * a * 1.05 for v in x], 1e300, order=3)
    t = sf.whittaker_eilers([v * a * 0.95 for v in x], 1e300, order=3)
    np.testing.assert_allclose(t, [v * (a * 0.95) for v in lead], rtol=1e-13)


def test_a_trend_beyond_the_doubles_raises() -> None:
    # the line through (0, 0) and (1, 1e308) is 2e308 at k = 2, past the largest double
    with pytest.raises(ValueError, match="exceeds"):
        sf.whittaker_eilers([0.0, 1e308, 5.0, 5.0], 1e300, weights=[1.0, 1.0, 0.0, 0.0])


def test_the_largest_square_root_ratio_allowed() -> None:
    # w = 2^1023 against lam = 2^-978: sqrt(w/lam) = sqrt(2) 2^1000, half the exponents' difference
    # 1000, allowed; lam = 2^-979 makes it 1001, which raises (ADRs 0723, 0724)
    x = [1.0, 2.0, 0.5]
    t = sf.whittaker_eilers(x, 2.0**-978, order=1, weights=[2.0**1023] * 3)
    np.testing.assert_allclose(t, exact_weighted(x, [2.0**1023] * 3, 2.0**-978, 1), rtol=1e-15)
    with pytest.raises(ValueError, match="too large"):
        sf.whittaker_eilers(x, 2.0**-979, order=1, weights=[2.0**1023] * 3)


def test_weights_too_large_for_the_smoothing_raise() -> None:
    # w/lam about 2^2097: sqrt(w/lam) above 2^1000, where the rotations could overflow
    with pytest.raises(ValueError, match="too large"):
        sf.whittaker_eilers([1.0, 2.0, 0.5], 5e-324, order=1, weights=[1e308] * 3)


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
