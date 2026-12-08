"""Runs test (ADR 0361)."""

from __future__ import annotations

import math

import numpy as np
import pytest

import signalforge as sf


def test_iid_noise_has_a_small_z() -> None:
    z = [sf.runs_test(np.random.default_rng(s).standard_normal(300)).z for s in range(300)]
    assert abs(np.mean(z)) < 0.2
    assert np.std(z) == pytest.approx(1.0, abs=0.15)


def test_a_trend_has_two_runs() -> None:
    assert sf.runs_test(np.arange(10.0)).runs == 2


def test_rejects_a_constant_record() -> None:
    with pytest.raises(ValueError):
        sf.runs_test([1.0, 1.0, 1.0])


@pytest.mark.parametrize(
    ("values", "shift"),
    [([3.0, 1.0, 4.0, 1.0, 5.0, 9.0, 2.0, 6.0], 1020), ([1.75, 1.5] * 7 + [1.75], 1023)],
)
def test_a_record_past_the_doubles_has_the_runs_of_the_unscaled_one(
    values: list[float], shift: int
) -> None:
    # the plain sum overflows, so the mean was +inf and every sample below it; the second
    # record's sum is 24.5 * 2^1023, so the scale must take it down by 2^5 (ADR 0689)
    x = np.array(values)
    assert sf.runs_test(np.ldexp(x, shift)) == sf.runs_test(x)


def test_a_subnormal_record_has_the_runs_of_the_unscaled_one() -> None:
    # 0, a, 0, a, 0 with a = 2^-1074: the plain mean 2a/5 rounds to 0, dropping the zeros
    x = np.array([0.0, 1.0, 0.0, 1.0, 0.0])
    assert sf.runs_test(np.ldexp(x, -1074)) == sf.runs_test(x)


def test_values_far_below_the_largest_keep_their_side() -> None:
    # 2^1000, -2^1000, t, -t, t with t = 2^-80: the mean is t/5, so the signs are + - + - +;
    # n1 = 3, n2 = 2, 5 runs, z = (5 - 12/5 - 1)/sqrt(12*7/(25*4)) (ADR 0689)
    t = 2.0**-80
    r = sf.runs_test([2.0**1000, -(2.0**1000), t, -t, t])
    assert r.runs == 5
    assert r.z == pytest.approx(1.6 / math.sqrt(0.84), rel=1e-15, abs=0)
