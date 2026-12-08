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
    assert sf.lowess(x, 5, iterations=1)[0] == pytest.approx(-3.0, rel=1e-15, abs=0)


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
    assert y[2] == pytest.approx(1.0, rel=1e-15, abs=0)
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


@pytest.mark.parametrize("degree", [0, 1, 2])
def test_the_largest_double_comes_back_at_long_spans(degree: int) -> None:
    # the rotations' rounding grows with the span: constant M overshoots by about 2^-46 at span
    # 2000 and more beyond, which is still rounding (ADR 0734)
    big = 1.7976931348623157e308
    for n in (2000, 3000):
        for its in (0, 3):
            out = sf.lowess([big] * n, n, iterations=its, degree=degree)
            assert np.all(np.abs(out - big) <= 1e-12 * big), (n, its)


def test_a_fit_just_past_the_rounding_raises() -> None:
    # one sample below M and six at M, span 6, degree 2, no pass: the exact parabola at 2 is past M
    # by 1.2e-14 of it at the first value, within rounding, and by 2.0e-14 at the second, beyond
    # the span's rounding (2^-46 + 6 * 2^-52 = 1.55e-14), from the exact generator (ADR 0734)
    big = 1.7976931348623157e308
    out = sf.lowess([1.7976931348620367e308] + [big] * 6, 6, iterations=0, degree=2)
    assert out[2] == big
    with pytest.raises(ValueError, match="exceeds the largest double"):
        sf.lowess([1.7976931348618507e308] + [big] * 6, 6, iterations=0, degree=2)


@pytest.mark.parametrize(
    ("drop", "past"), [(1.797693134822399e308, False), (1.7976931347601287e308, True)]
)
def test_the_rounding_grows_with_the_span(drop: float, past: bool) -> None:
    # span 200, degree 1, no pass, 199 samples at M and the 101st lowered: the line at the first
    # is past M by 4.7e-14 of it at the first value and 1.2e-13 at the second, either side of
    # the span's rounding (2^-46 + 200 * 2^-52 = 5.9e-14), from the exact generator (ADR 0734)
    big = 1.7976931348623157e308
    x = [big] * 200
    x[100] = drop
    if past:
        with pytest.raises(ValueError, match="exceeds the largest double"):
            sf.lowess(x, 200, iterations=0, degree=1)
    else:
        assert sf.lowess(x, 200, iterations=0, degree=1)[0] == big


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


@pytest.mark.parametrize("degree", [0, 1, 2])
@pytest.mark.parametrize("span", [2, 3, 6, 11])
def test_positions_at_the_indices_are_the_default(degree: int, span: int) -> None:
    # Cleveland's sliding window at 0, 1, ..., N - 1 is the default window, ties to the left
    # (ADR 0733); the rows are scaled differently, so the two agree to rounding
    rng = np.random.default_rng(733)
    x = rng.normal(size=11)
    x[4] += 6.0
    got = sf.lowess(x, span, degree=degree, positions=np.arange(11.0))
    np.testing.assert_allclose(got, sf.lowess(x, span, degree=degree), rtol=0, atol=1e-13)


def test_positions_hand_example() -> None:
    # positions (0, 1, 3), samples (0, 3, 0), span 3, no pass. At 0: h = 3, q = (0, 1/3, 1),
    # weights (1, (26/27)^3, 0), the line through (0, 0), (1, 3): 0. At 1: h = 2, weights
    # ((7/8)^3, 1, 0): 3. At 3: h = 3, weights (0, (19/27)^3, 1), the line through (1, 3), (3, 0)
    # at 3: 0. Degree 0 at 0 is the weighted mean 3 (26/27)^3 / (1 + (26/27)^3) = 52728/37259
    p = [0.0, 1.0, 3.0]
    np.testing.assert_allclose(
        sf.lowess([0.0, 3.0, 0.0], 3, iterations=0, positions=p), [0, 3, 0], rtol=0, atol=1e-15
    )
    got = sf.lowess([0.0, 3.0, 0.0], 3, iterations=0, degree=0, positions=p)
    assert got[0] == pytest.approx(52728 / 37259, rel=1e-15, abs=0)


def test_tied_positions_count_once() -> None:
    # positions (0, 0, 1, 1), span 2: each window is one tied pair, h = 0, both weigh 1, and one
    # distinct position fixes only the mean (ADR 0733)
    got = sf.lowess([1.0, 3.0, 5.0, 7.0], 2, iterations=0, positions=[0.0, 0.0, 1.0, 1.0])
    np.testing.assert_allclose(got, [2.0, 2.0, 6.0, 6.0], rtol=1e-15)


@pytest.mark.parametrize("degree", [1, 2])
@pytest.mark.parametrize("span", [3, 5, 9, 30])
def test_a_polynomial_in_the_positions_comes_back(degree: int, span: int) -> None:
    rng = np.random.default_rng(span)
    p = np.cumsum(rng.uniform(0.01, 3.0, size=30)) - 20.0
    x = 1.5 - 0.25 * p + (0.0625 * p * p if degree == 2 else 0.0)
    got = sf.lowess(x, span, degree=degree, positions=p)
    np.testing.assert_allclose(got, x, rtol=0, atol=1e-12 * np.max(np.abs(x)))


def test_clustered_positions_do_not_underflow() -> None:
    # at 0 the window is (0, 1e-200, 0.5) with h = 0.5: the first two weigh 1 and the third 0, so
    # the line through two points 1e-200 apart gives the sample; offsets of 1e-200 square to 0,
    # so the rows take them relative to the weighing spread (ADR 0733)
    p = [0.0, 1e-200, 0.5]
    np.testing.assert_allclose(
        sf.lowess([5.0, 7.0, 100.0], 3, iterations=0, positions=p), [5, 7, 100], rtol=1e-15
    )
    q = [0.0, 1e-200, 2e-200, 3e-200, 1.0]
    y = [1.0, 2.0, 5.0, 10.0, 0.0]
    got = sf.lowess(y, 4, iterations=0, degree=2, positions=q)
    np.testing.assert_allclose(got[:4], y[:4], rtol=1e-14)


def test_a_weightless_far_position_does_not_overflow() -> None:
    # at 0 and 1e-300 the window reaches 1e300, which weighs 0, so the line through the first two
    # gives each its sample; 1e300 over the weighing spread 1e-300 overflows, and 0 times it
    # must not make the row NaN (ADR 0733)
    got = sf.lowess([5.0, 7.0, 100.0], 3, iterations=0, positions=[0.0, 1e-300, 1e300])
    np.testing.assert_allclose(got, [5, 7, 100], rtol=1e-15)


def test_positions_scale_and_shift() -> None:
    rng = np.random.default_rng(7330)
    p = np.cumsum(rng.uniform(0.0, 2.0, size=25))
    x = rng.normal(size=25)
    base = sf.lowess(x, 7, degree=2, positions=p)
    for scale in (2.0**-1000, 2.0**900):
        np.testing.assert_allclose(
            sf.lowess(x, 7, degree=2, positions=p * scale), base, rtol=0, atol=1e-13
        )
    np.testing.assert_array_equal(sf.lowess(x, 7, positions=p), sf.lowess(x, 7, positions=p + 0.0))


def test_positions_spanning_the_doubles() -> None:
    # differences up to 2M are taken at half scale where they would overflow (ADR 0733)
    big = 1.7976931348623157e308
    p = [-big, -0.5 * big, 0.0, 0.5 * big, big]
    x = [1.0, 2.0, 3.0, 4.0, 5.0]
    for span in (4, 5):
        np.testing.assert_allclose(sf.lowess(x, span, positions=p), x, rtol=1e-14)


def test_only_a_window_that_overflows_is_at_half_scale() -> None:
    # halving 5e-324 rounds it to 0, so a window at half scale would join 0 and 5e-324; span 2
    # at degree 0 weighs one position each, so the fit is each sample (ADR 0733). Exact generator
    got = sf.lowess([1, 2, 4, 8], 2, degree=0, positions=[0, 5e-324, 1e-323, 1.5e-323])
    np.testing.assert_array_equal(got, [1, 2, 4, 8])


@pytest.mark.parametrize("gap", [1e-6, 1e-12, 1e-20, 1e-200])
def test_an_interpolating_fit_is_the_samples(gap: float) -> None:
    # at 0 and gap the weighing positions are (0, gap, 0.5): three, so the exact parabola
    # interpolates and the fit at each is its sample, however close 0 and gap are; the
    # coefficients grow as 1/gap and lost about 4 eps/gap, or the degree (ADR 0735)
    got = sf.lowess([1.0, 2.0, 0.0, 5.0], 4, iterations=0, degree=2, positions=[0, gap, 0.5, 1])
    np.testing.assert_allclose(got, [1.0, 2.0, 0.0, 5.0], rtol=1e-15, atol=1e-15)


@pytest.mark.parametrize("iterations", [0, 2])
def test_an_interpolating_fit_is_the_tied_mean(iterations: int) -> None:
    # at 1 the weighing positions are (1e-9, 0.5, 1), 1e-9 weighing 2.7e-26: the parabola
    # interpolates, so the fit is the mean of the samples at 1, 4.5; the rotations lost 4e-9
    # through the slight row (ADR 0735). Exact generator: (2, 2, 2, 0, 4.5, 4.5)
    x = [1.0, 3.0, 2.0, 0.0, 5.0, 4.0]
    got = sf.lowess(x, 6, iterations=iterations, degree=2, positions=[0, 0, 1e-9, 0.5, 1, 1])
    np.testing.assert_allclose(got, [2.0, 2.0, 2.0, 0.0, 4.5, 4.5], rtol=1e-15, atol=1e-15)


@pytest.mark.parametrize(
    ("gap", "want"),
    [
        (1e-8, [1.161577617146777e-17, 0.83333334, 0.33333332666666654, -1 / 6, 1.19e-16]),
        (1e-16, [0.0, 0.8333333333333334, 0.33333333333333326, -1 / 6, 0.0]),
        (1e-100, [0.0, 0.8333333333333334, 0.3333333333333333, -1 / 6, 0.0]),
    ],
)
def test_a_close_triple_in_a_least_squares_fit(gap: float, want: list[float]) -> None:
    # four distinct weighing positions, three of them gap apart: a least squares parabola whose
    # coefficients grow as 1/gap; with the constant column first the back-substitution cancelled
    # them, 0.05 lost at 1e-16 and the degree at 1e-100 (ADR 0737). Exact generator
    got = sf.lowess(
        [0.0, 1.0, 0.0, 0.0, 0.0], 5, iterations=0, degree=2, positions=[-1, 0, gap, 2 * gap, 0.5]
    )
    np.testing.assert_allclose(got, want, rtol=1e-15, atol=4e-16)


@pytest.mark.parametrize(
    ("x", "p", "span", "iterations", "degree", "want"),
    [
        # at 0 and 2 both samples weigh 0 after the pass and only 4 weighs (6 is at the edge):
        # one distinct position, not the sample's own, so the degree 0 fit there
        ([1, 20, 2, 1, 2], [0, 2, 4, 6, 6], 4, 1, 1, [2, 2, 2, 1.5, 1.5]),
        # after the first pass the three at 5 weigh 0 and two distinct positions weigh: the line,
        # a degree 2 fit there being singular
        ([1, 1, -60, 20, 2, 1, 3], [1, 3, 5, 5, 5, 6, 6], 7, 2, 2, [1, 1, 2, 2, 2, 2, 2]),
        # at 1 nothing weighs after the pass: the samples themselves
        (
            [-1, 60, -2, -2, -1, 3],
            [1, 1, 2, 2, 3, 5],
            4,
            1,
            0,
            [-1, 60, -2, -2, -1.5795665802002055, 1.9151072589866693],
        ),
    ],
)
def test_a_fit_below_the_degree_where_few_positions_weigh(
    x: list[float], p: list[float], span: int, iterations: int, degree: int, want: list[float]
) -> None:
    # the lower degrees are fitted where the sample's own position weighs 0 and fewer distinct
    # positions than coefficients weigh (ADR 0737). Exact generator
    got = sf.lowess(x, span, iterations=iterations, degree=degree, positions=p)
    np.testing.assert_allclose(got, want, rtol=1e-15)


@pytest.mark.parametrize(("degree", "want"), [(2, [1, -1, 0.5, 0.25]), (1, [0, 0, 0.5, 0.25])])
def test_an_offset_that_underflows_is_not_the_own_position(degree: int, want: list[float]) -> None:
    # at 0 and 5e-324 the weighing positions are (0, 5e-324, 4): v = 5e-324/8 underflows to 0,
    # but three distinct positions weigh, so the exact parabola interpolates and the fit is the
    # sample, not the mean of the two; the line, a least squares fit, is that mean (ADR 0738).
    # Exact generator
    got = sf.lowess([1, -1, 0.5, 0.25], 4, iterations=0, degree=degree, positions=[0, 5e-324, 4, 8])
    np.testing.assert_allclose(got, want, rtol=1e-15)


@pytest.mark.parametrize(
    ("x", "p", "span", "iterations", "degree", "want"),
    [
        # at 0 the weighing positions are (0, 0, 5e-324, 4): three, so the parabola interpolates
        # and the fit is the mean at 0, 2; four rows would make it least squares, where the
        # underflowing v merges all three samples near 0
        ([1, 3, -1, 0.5, 0.25], [0, 0, 5e-324, 4, 8], 5, 0, 2, [2, 2, -1, 0.5, 0.25]),
        # 60 weighs 0 after a pass; the other samples at 1 still count, so at 1e-323 two positions
        # weigh and the fit is their weighted mean, not the sample
        (
            [0, 60, -3, 3, -2, -2],
            [1e-323, 1, 1, 1, 1, 3],
            6,
            2,
            0,
            [
                -0.4028745967482742,
                -0.45346912271282735,
                -0.45346912271282735,
                -0.45346912271282735,
                -0.45346912271282735,
                -1.2752385499710277,
            ],
        ),
    ],
)
def test_each_distinct_position_counts_once(
    x: list[float], p: list[float], span: int, iterations: int, degree: int, want: list[float]
) -> None:
    # (ADR 0738) Exact generator
    got = sf.lowess(x, span, iterations=iterations, degree=degree, positions=p)
    np.testing.assert_allclose(got, want, rtol=1e-15)


def test_a_pivot_rounded_to_zero_drops_the_degree() -> None:
    # at 0 the weighing positions are (0, 1e-200, 2e-200, 0.5): four, so no interpolation; 1e-200
    # over 0.5 squares to 0 in the rotations, the degree 2 pivot is 0 and the fit is the line,
    # (2, 2, 2, 0, 5) by the exact generator at degree 1 (ADR 0733); the exact parabola gives
    # the samples, which no double fit of these rows tells from the line
    got = sf.lowess(
        [1.0, 2.0, 3.0, 0.0, 5.0], 5, iterations=0, degree=2, positions=[0, 1e-200, 2e-200, 0.5, 1]
    )
    np.testing.assert_allclose(got, [2.0, 2.0, 2.0, 0.0, 5.0], rtol=1e-15)


@pytest.mark.parametrize(
    "positions",
    [
        [0.0, 1.0],
        [0.0, 1.0, 2.0, 3.0],
        [0.0, 2.0, 1.0],
        [1.0, 0.0, 2.0],
        [0.0, math.nan, 2.0],
        [-math.inf, 0.0, 2.0],
        [0.0, math.inf, math.inf],
        [0.0, 1.0 + 1j, 2.0],
        [[0.0, 1.0, 2.0]],
    ],
)
def test_bad_positions_raise(positions: list[Any]) -> None:
    with pytest.raises(ValueError):
        sf.lowess([1.0, 2.0, 3.0], 2, positions=positions)


def test_positions_are_checked_finite_before_their_order() -> None:
    # both languages name the same fault where both are present
    with pytest.raises(ValueError, match="positions must be finite"):
        sf.lowess([1.0, 2.0, 3.0], 2, positions=[1.0, 0.0, math.nan])
