"""LOWESS (ADR 0713)."""

from __future__ import annotations

import math
from typing import Any

import numpy as np
import pytest

import signalforge as sf


@pytest.mark.parametrize("span", [3, 4, 7, 20])
def test_a_line_comes_back(span: int) -> None:
    x = 1.5 - 0.25 * np.arange(20)
    np.testing.assert_allclose(sf.lowess(x, span), x, rtol=0, atol=1e-14)


def test_passes_shrug_off_outliers() -> None:
    rng = np.random.default_rng(713)
    j = np.arange(200)
    truth = np.sin(2 * math.pi * j / 100)
    x = truth + 0.05 * rng.normal(size=200)
    x[[30, 90, 150]] += 5.0
    robust = sf.lowess(x, 21)
    plain = sf.lowess(x, 21, iterations=0)
    assert np.max(np.abs(robust - truth)) < 0.1
    assert np.max(np.abs(plain - truth)) > 0.3


@pytest.mark.parametrize("shift", [1000, -1000])
def test_scales_exactly(shift: int) -> None:
    x = np.array([2.0, 3.5, 2.5, 4.0, 3.75, 5.0, 4.5, 6.0, 1.0, 2.25])
    np.testing.assert_array_equal(
        sf.lowess(np.ldexp(x, shift), 5), np.ldexp(sf.lowess(x, 5), shift)
    )


def test_a_lone_weighted_sample_gives_its_value() -> None:
    # after the first fit the bisquare zeroes samples 0, 1 and 2, and sample 4 is at the tricube's
    # edge, so only sample 3 weighs in the first window and the fit there is its value
    x = [39.0, -57.0, 2.0, -3.0, -3.0, -3.0, -1.0, -1.0]
    assert sf.lowess(x, 5, iterations=1)[0] == pytest.approx(-3.0, rel=1e-15)


def test_span_two_and_zero_passes() -> None:
    x = [1.0, -2.0, 0.5, 4.0]
    np.testing.assert_array_equal(sf.lowess(x, 2), x)
    assert sf.lowess(x, 3, iterations=0).dtype == np.float64


@pytest.mark.parametrize("span", [4, 7, 20])
def test_a_parabola_comes_back_at_degree_two(span: int) -> None:
    j = np.arange(20.0)
    x = 0.5 - 0.25 * j + 0.125 * j * j
    np.testing.assert_allclose(sf.lowess(x, span, degree=2), x, rtol=0, atol=1e-12)


def test_degree_zero_is_the_weighted_mean() -> None:
    # by hand: at 0 the window 0..2 has h = 2 and weights 1, (7/8)^3 = 343/512, 0 on (0, 3), so the
    # mean is 3 (343/512)/(855/512) = 343/285; at 1 only index 1 weighs; at 2 and 3 only zeros do
    y = sf.lowess([0.0, 3.0, 0.0, 0.0], 3, iterations=0, degree=0)
    np.testing.assert_allclose(y, [343 / 285, 3.0, 0.0, 0.0], rtol=1e-15, atol=0)


def test_degree_two_through_three_weighing_samples() -> None:
    # at 2 the window 0..4 has h = 2, so only 1, 2 and 3 weigh and the parabola through
    # (-1, 0), (0, 1), (1, 0) gives 1, where a line gives the weighted mean
    # 1/(1 + 2 (343/512)) = 256/599
    y = sf.lowess([0.0, 0.0, 1.0, 0.0, 0.0], 5, iterations=0, degree=2)
    assert y[2] == pytest.approx(1.0, rel=1e-15)
    assert sf.lowess([0.0, 0.0, 1.0, 0.0, 0.0], 5, iterations=0)[2] == pytest.approx(256 / 599)


def test_degree_two_drops_to_the_line_where_two_samples_weigh() -> None:
    # span 3: at an end two samples weigh, so the line through them gives the end sample;
    # inside only the sample itself weighs
    x = [1.0, -2.0, 0.5, 4.0, -3.0]
    np.testing.assert_allclose(sf.lowess(x, 3, iterations=0, degree=2), x, rtol=1e-15, atol=0)


@pytest.mark.parametrize("shift", [1000, -1000])
def test_degree_two_scales_exactly(shift: int) -> None:
    x = np.array([2.0, 3.5, 2.5, 4.0, 3.75, 5.0, 4.5, 6.0, 1.0, 2.25])
    np.testing.assert_array_equal(
        sf.lowess(np.ldexp(x, shift), 6, degree=2), np.ldexp(sf.lowess(x, 6, degree=2), shift)
    )


@pytest.mark.parametrize("degree", [-1, 3, 1.0, True])
def test_bad_degree_raises(degree: Any) -> None:
    with pytest.raises(ValueError):
        sf.lowess([1.0, 2.0, 3.0], 2, degree=degree)


@pytest.mark.parametrize(
    ("samples", "span", "iterations"),
    [
        ([1.0], 2, 3),
        ([1.0, 2.0, 3.0], 1, 3),
        ([1.0, 2.0, 3.0], 4, 3),
        ([1.0, 2.0, 3.0], 2.5, 3),
        ([1.0, 2.0, 3.0], True, 3),
        ([1.0, 2.0, 3.0], 2, -1),
        ([1.0, 2.0, 3.0], 2, 1.0),
        ([1.0, math.inf, 3.0], 2, 3),
        ([1.0 + 1j, 2.0, 3.0], 2, 3),
        ([[1.0, 2.0, 3.0]], 2, 3),
        (["1", "2", "3"], 2, 3),
    ],
)
def test_bad_arguments_raise(samples: list[Any], span: Any, iterations: Any) -> None:
    with pytest.raises(ValueError):
        sf.lowess(samples, span, iterations=iterations)


@pytest.mark.parametrize("degree", [0, 1, 2])
def test_the_largest_double_comes_back(degree: int) -> None:
    # every fit of constant data is that constant; at +-M the rotations can round the scaled fit a
    # few ulps either side, and past M is within rounding of M, not beyond the doubles (ADR 0732)
    big = 1.7976931348623157e308
    for sign in (1.0, -1.0):
        for n in range(2, 13):
            for span in range(2, n + 1):
                for its in (0, 3):
                    out = sf.lowess([sign * big] * n, span, iterations=its, degree=degree)
                    assert np.all(np.abs(out - sign * big) <= 1e-14 * big), (n, span, its)


def test_a_fit_beyond_the_doubles_raises() -> None:
    # the exact fit at 0 of (1, 1, -1, 1e308/M) times s*M, span 4, no pass, is 1.2395 s M, from the
    # exact generator: 0.9916 M at s = 0.8 comes back, 1.004 M at s = 0.81 raises
    big = 1.7976931348623157e308
    for s in (0.8, 0.81):
        x = [s * big, s * big, -s * big, s * 1e308]
        if s == 0.8:
            assert sf.lowess(x, 4, iterations=0)[0] == pytest.approx(0.9916356357097069 * big)
        else:
            with pytest.raises(ValueError, match="exceeds the largest double"):
                sf.lowess(x, 4, iterations=0)
