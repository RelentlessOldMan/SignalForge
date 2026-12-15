"""Decay time from a curve (conventions: Decay time from a curve; ADR 0184)."""

from __future__ import annotations

import math

import numpy as np
import pytest

import signalforge as sf


def test_reverberation_time_is_the_decay_time_of_the_schroeder_decay() -> None:
    rng = np.random.default_rng(34)
    h = rng.standard_normal(6000) * 0.998 ** np.arange(6000)
    d = sf.schroeder_decay(h)
    assert sf.reverberation_time(h, 8000.0) == sf.decay_time(d, 8000.0)
    assert sf.reverberation_time(h, 8000.0, start_db=0.0, stop_db=-10.0) == sf.decay_time(
        d, 8000.0, start_db=0.0, stop_db=-10.0
    )


def test_a_compensated_decay_can_be_fitted() -> None:
    rng = np.random.default_rng(35)
    h = rng.standard_normal(8000) * (0.999 ** np.arange(8000) + 0.002)
    t = sf.decay_time(sf.noise_compensated_decay(h, tail=0.25), 8000.0)
    assert np.isfinite(t) and t > 0


def test_slope_times_rate_past_the_doubles() -> None:
    # ADR 0843: m fs overflowed to -inf and gave 0, or underflowed to 0 and raised
    assert sf.decay_time([0.0, -10.0, -20.0, -30.0], 1e308) == pytest.approx(
        6e-308, rel=1e-12, abs=0
    )
    d = [-1e-20 * n for n in range(5)]
    assert sf.decay_time(d, 1e-305, start_db=-0.5e-20, stop_db=-2.5e-20) == math.inf
