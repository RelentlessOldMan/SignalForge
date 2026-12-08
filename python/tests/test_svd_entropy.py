"""SVD entropy (ADR 0342)."""

from __future__ import annotations

import math

import numpy as np
import pytest

import signalforge as sf


def test_a_sine_fills_two_directions() -> None:
    # A zero-mean sine embedded in 4 dimensions has rank 2 and, over whole periods with a
    # quarter-period delay, two equal singular values: ln 2 / ln 4 = 1/2.
    x = np.sin(2 * np.pi * np.arange(400) / 20)
    assert sf.svd_entropy(x, 4, 5) == pytest.approx(math.log(2) / math.log(4), abs=0.02)


def test_noise_is_close_to_one() -> None:
    x = np.random.default_rng(39).standard_normal(4000)
    assert sf.svd_entropy(x, 6) > 0.98


def test_scale_changes_nothing() -> None:
    x = np.random.default_rng(40).standard_normal(300)
    assert sf.svd_entropy(-3 * x, 4) == pytest.approx(sf.svd_entropy(x, 4), rel=1e-12, abs=0)


def test_rejects_zeros() -> None:
    with pytest.raises(ValueError):
        sf.svd_entropy(np.zeros(10), 3)


@pytest.mark.parametrize("shift", [1020, -1000, -1060])
def test_scaled_samples_give_the_same_value(shift: int) -> None:
    # the singular values scale with the samples and the shares do not: near 2^1023 the SVD
    # overflowed, and near 2^-1000 its squares underflowed; past 2^+-200 the samples are now
    # taken at a power-of-2 scale (ADR 0695)
    x = np.array([0.25, -1.5, 3.0, 2.75, -0.5, 0.125, 1.0, -2.25, 0.375, 2.5, -1.25, 0.75])
    assert sf.svd_entropy(np.ldexp(x, shift), 3) == sf.svd_entropy(x, 3)
