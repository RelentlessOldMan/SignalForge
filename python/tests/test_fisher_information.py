"""Fisher information (ADR 0351)."""

from __future__ import annotations

import numpy as np
import pytest

import signalforge as sf


def test_a_sine_is_more_ordered_than_noise() -> None:
    # A sine has rank 2 in any embedding; white noise spreads over all of it.
    sine = np.sin(2 * np.pi * np.arange(500) / 23)
    noise = np.random.default_rng(57).standard_normal(500)
    assert sf.fisher_information(sine, 6) > sf.fisher_information(noise, 6)


def test_a_rank_one_embedding_is_one() -> None:
    # A constant has one singular value: (0 - 1)^2 / 1, and the zero terms count 0.
    assert sf.fisher_information(np.full(20, 3.0), 4) == pytest.approx(1.0, abs=1e-12)


def test_rejects_all_zero() -> None:
    with pytest.raises(ValueError):
        sf.fisher_information(np.zeros(8), 2)


@pytest.mark.parametrize("shift", [1020, -1000, -1060])
def test_scaled_samples_give_the_same_value(shift: int) -> None:
    # the singular values scale with the samples and the shares do not: near 2^1023 the SVD
    # overflowed, and near 2^-1000 its squares underflowed; past 2^+-200 the samples are now
    # taken at a power-of-2 scale (ADR 0695)
    x = np.array([0.25, -1.5, 3.0, 2.75, -0.5, 0.125, 1.0, -2.25, 0.375, 2.5, -1.25, 0.75])
    assert sf.fisher_information(np.ldexp(x, shift), 3) == sf.fisher_information(x, 3)
