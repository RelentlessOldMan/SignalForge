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
