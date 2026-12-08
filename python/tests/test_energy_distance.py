"""The energy distance (ADR 0404)."""

from __future__ import annotations

import math
import warnings

import numpy as np
import pytest

import signalforge as sf


def test_is_the_mean_gap_formula() -> None:
    rng = np.random.default_rng(145)
    x, y = rng.normal(0.4, 1.0, 50), rng.normal(0.0, 2.0, 35)

    def gap(p: np.ndarray, q: np.ndarray) -> float:
        return float(np.mean(np.abs(p[:, None] - q[None, :])))

    expected = 2 * gap(x, y) - gap(x, x) - gap(y, y)
    assert sf.energy_distance(x, y) == pytest.approx(expected, rel=1e-12, abs=0)


def test_is_symmetric_and_zero_for_the_same_values() -> None:
    rng = np.random.default_rng(146)
    x, y = rng.normal(0.3, 1.0, 30), rng.normal(0.0, 1.0, 20)
    assert sf.energy_distance(y, x) == pytest.approx(sf.energy_distance(x, y), rel=1e-12, abs=0)
    assert sf.energy_distance(x, x[::-1]) == pytest.approx(0.0, abs=1e-13)


def test_rejects_an_empty_sample() -> None:
    with pytest.raises(ValueError):
        sf.energy_distance([], [1.0])


def test_records_past_the_doubles_scale_the_distance() -> None:
    # the distance is computed at a power-of-2 scale, exactly, and scaled back (ADR 0692)
    x, y = np.array([3.0, 1.0, 4.0, 1.0, 5.0]), np.array([2.0, 7.0, 1.0, 8.0, 2.0])
    want = np.ldexp(sf.energy_distance(x, y), 1020)
    assert sf.energy_distance(np.ldexp(x, 1020), np.ldexp(y, 1020)) == want


def test_equal_records_past_the_doubles_are_0() -> None:
    # every gap 3 2^1023 overflowed, and inf - inf gave NaN
    x = [1.5 * 2.0**1023, -1.5 * 2.0**1023]
    assert sf.energy_distance(x, x) == 0.0


def test_a_distance_past_the_doubles_is_inf_without_a_warning() -> None:
    # 2 |x - y| = 6 2^1023: past the doubles (ADR 0685)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert sf.energy_distance([-1.5 * 2.0**1023], [1.5 * 2.0**1023]) == math.inf


def test_a_cross_sum_near_the_bound_stays_finite() -> None:
    # 1205 of the 2025 cross gaps are 2a = 3.5 2^1023: a shift 2 short of the rule overflows
    # their sum; by hand E = 2 (p - q)^2 2a with p = 40/45, q = 17/45 (ADR 0692)
    a = 1.75 * 2.0**1023
    x, y = [a] * 40 + [-a] * 5, [a] * 17 + [-a] * 28
    assert sf.energy_distance(x, y) == pytest.approx(
        2 * (23 / 45) ** 2 * 3.5 * 2.0**1023, rel=1e-14, abs=0
    )
