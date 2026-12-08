"""Allan deviation (ADR 0327)."""

from __future__ import annotations

import math

import numpy as np
import pytest

import signalforge as sf


def test_white_frequency_noise_falls_as_one_over_root_tau() -> None:
    y = np.random.default_rng(11).standard_normal(200000) * 1e-9
    a = sf.allan_deviation(y, 0.01, [1, 10, 100])
    assert np.allclose(a.taus, [0.01, 0.1, 1.0])
    for m, s in zip([1, 10, 100], a.deviations, strict=True):
        assert s == pytest.approx(1e-9 / math.sqrt(m), rel=0.05, abs=0)


def test_drift_gives_d_tau_over_root_two() -> None:
    drift = 3e-7
    y = drift * 0.1 * np.arange(500)
    a = sf.allan_deviation(y, 0.1, [1, 7, 250])
    assert np.allclose(a.deviations, drift * a.taus / math.sqrt(2), rtol=1e-9, atol=0)


def test_rejects_a_float_factor() -> None:
    with pytest.raises(ValueError):
        sf.allan_deviation([0.0, 1.0, 2.0, 3.0], 1.0, [1.0])  # type: ignore[list-item]


@pytest.mark.parametrize("shift", [1020, -1000, -1060])
def test_scaled_samples_scale_the_deviations(shift: int) -> None:
    # the deviations scale with the samples: near 2^1023 the squares overflowed to inf, and near
    # 2^-1000 they underflowed to 0; past 2^+-200 the samples are now taken at a power-of-2 scale
    # and the deviations scaled back (ADR 0696)
    y = np.array(
        [
            0.25,
            -1.5,
            3.0,
            2.75,
            -0.5,
            0.125,
            1.0,
            -2.25,
            0.375,
            2.5,
            -1.25,
            0.75,
            0.0,
            1.5,
            -0.75,
            2.0,
        ]
    )
    plain = sf.allan_deviation(y, 0.5, [1, 2, 4])
    scaled = sf.allan_deviation(np.ldexp(y, shift), 0.5, [1, 2, 4])
    np.testing.assert_array_equal(scaled.taus, plain.taus)
    np.testing.assert_array_equal(scaled.deviations, np.ldexp(plain.deviations, shift))
