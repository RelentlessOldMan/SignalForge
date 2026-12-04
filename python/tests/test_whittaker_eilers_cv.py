"""Leave-one-out cross-validation of the Whittaker-Eilers smoother (ADR 0726)."""

from __future__ import annotations

import math
import sys
import time

import numpy as np
import pytest
from test_whittaker_eilers import exact_weighted

import signalforge as sf


def loo_score(x: list[float], lam: float, d: int) -> float:
    # each sample left out by a weight of 0 and predicted by the exact refit of the rest
    n = len(x)
    s = 0.0
    for i in range(n):
        w = [1.0] * n
        w[i] = 0.0
        s += (x[i] - exact_weighted(x, w, lam, d)[i]) ** 2
    return math.sqrt(s / n)


def test_hand_example() -> None:
    # x = (0, 1), d = 1, lam = 1: each sample left out is predicted by the other, so the
    # leave-one-out residuals are -1 and 1 and the score is 1
    assert sf.whittaker_eilers_cv([0.0, 1.0], 1.0, order=1) == pytest.approx(1.0, rel=1e-15)
    # x = (0, 3, 0): leaving out the middle the refit is (0, 0, 0), error 3; leaving out the
    # first, t0 = t1 and (3 - t1)^2 + t2^2 + (t2 - t1)^2 is least at t1 = 2, t2 = 1, error -2
    got = sf.whittaker_eilers_cv([0.0, 3.0, 0.0], 1.0, order=1)
    assert got == pytest.approx(math.sqrt(17 / 3), rel=1e-15)


@pytest.mark.parametrize("d", [1, 2, 3, 4])
@pytest.mark.parametrize("lam", [1e-3, 0.5, 1.0, 7.0, 1e4, 1e8])
def test_matches_exact_leave_one_out_refits(d: int, lam: float) -> None:
    rng = np.random.default_rng(726 + d)
    x = rng.normal(size=14).tolist()
    assert sf.whittaker_eilers_cv(x, lam, order=d) == pytest.approx(loo_score(x, lam, d), rel=1e-10)


@pytest.mark.parametrize("d", [1, 2, 3])
def test_a_polynomial_below_the_order_scores_zero(d: int) -> None:
    # the trend is the polynomial itself and so is every refit
    x = [float((k - 3) ** (d - 1)) for k in range(12)]
    assert sf.whittaker_eilers_cv(x, 50.0, order=d) == pytest.approx(0.0, abs=1e-12)


def test_scales_exactly_with_powers_of_two() -> None:
    x = np.random.default_rng(3).normal(size=30)
    base = sf.whittaker_eilers_cv(x, 20.0, order=2)
    for k in (-1000, -300, 300, 1000):
        assert sf.whittaker_eilers_cv(np.ldexp(x, k), 20.0, order=2) == math.ldexp(base, k)


def test_a_minimum_inside_the_range() -> None:
    # a smooth curve plus noise: the score falls from lam near 0, which fits the noise, and
    # rises again towards lam = infinity, which fits a line
    k = np.arange(200)
    x = np.sin(2 * np.pi * k / 100) + np.random.default_rng(9).normal(scale=0.3, size=200)
    lams = [10.0**p for p in range(-2, 9)]
    scores = [sf.whittaker_eilers_cv(x, v, order=2) for v in lams]
    best = int(np.argmin(scores))
    assert 0 < best < len(lams) - 1


def test_all_zero_samples_score_zero() -> None:
    assert sf.whittaker_eilers_cv([0.0] * 5, 3.0) == 0.0


def test_cost_is_linear_in_the_length() -> None:
    x = np.random.default_rng(5).normal(size=200000)
    start = time.perf_counter()
    sf.whittaker_eilers_cv(x, 1e4, order=3)
    assert time.perf_counter() - start < 30


@pytest.mark.parametrize(
    ("samples", "lam", "order"),
    [
        ([1.0, 2.0, 3.0], 0.0, 2),
        ([1.0, 2.0], 1.0, 2),
        ([1.0, 2.0, 3.0], -1.0, 1),
        ([1.0, 2.0, 3.0], math.inf, 1),
        ([1.0, math.nan, 3.0], 1.0, 1),
        ([], 1.0, 1),
        ([1.0, 2.0, 3.0], 1.0, 0),
        ([1.0, 2.0, 3.0], 1.0, 7),
        ([1.0j, 2.0, 3.0], 1.0, 1),
    ],
)
def test_bad_arguments_raise(samples: list[complex], lam: float, order: int) -> None:
    with pytest.raises(ValueError):
        sf.whittaker_eilers_cv(samples, lam, order=order)


def test_a_score_beyond_the_doubles_raises() -> None:
    big = sys.float_info.max
    with pytest.raises(ValueError, match="exceeds"):
        sf.whittaker_eilers_cv([big, -big, big, -big, big, -big], 1e6, order=3)
