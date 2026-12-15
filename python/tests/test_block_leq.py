"""Short Leq series and sound exposure (conventions: Short Leq series and sound exposure;
ADR 0170)."""

from __future__ import annotations

import math
import warnings

import numpy as np
import pytest

import signalforge as sf


def test_block_means_average_to_the_overall_leq() -> None:
    x = np.random.default_rng(5).standard_normal(48000)
    blocks = sf.block_leq(x, 48000.0, 0.1)
    assert blocks.shape == (10,)
    assert blocks.mean() == pytest.approx(sf.power_stats(x).mean_power, rel=1e-12, abs=0)


def test_exposure_is_leq_times_duration() -> None:
    x = np.random.default_rng(6).standard_normal(12000)
    assert sf.sound_exposure(x, 8000.0) == pytest.approx(
        sf.power_stats(x).mean_power * 1.5, rel=1e-12, abs=0
    )


def test_bounds_past_the_doubles() -> None:
    # ADR 0836: time * fs past the doubles is clipped to the length, as in C#; floor(inf) raised
    # OverflowError
    assert list(sf.block_leq([1.0, 2.0], 1e300, 1e300)) == []


def test_squares_past_the_doubles() -> None:
    # ADR 0844: the squares overflowed to inf or underflowed to 0 before the mean or the division
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        got = sf.block_leq([1e154, 1e154, 1e154, 1e-154], 1.0, 2.0)
        assert got[0] == pytest.approx(1e308, rel=1e-14, abs=0)
        assert got[1] == pytest.approx(5e307, rel=1e-14, abs=0)
        assert sf.sound_exposure([1e155], 1e10) == pytest.approx(1e300, rel=1e-14, abs=0)
        assert sf.sound_exposure([1e154j, 1e154], 2.0) == pytest.approx(1e308, rel=1e-14, abs=0)
        assert sf.sound_exposure([3e-170, 4e-170], 1e-300) == pytest.approx(
            2.5e-39, rel=1e-14, abs=0
        )
        assert sf.block_leq([1e155, 0.0], 1.0, 1.0)[0] == math.inf
        assert sf.sound_exposure([1e155j], 1e10) == pytest.approx(1e300, rel=1e-14, abs=0)
        assert sf.block_leq([1e155j], 1.0, 1.0)[0] == math.inf
