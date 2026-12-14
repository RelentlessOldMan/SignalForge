"""Lateral energy fraction (conventions: Lateral energy fraction; ADR 0175)."""

from __future__ import annotations

import numpy as np
import pytest

import signalforge as sf


def test_a_cosine_weighted_eight_gives_cos_squared() -> None:
    ir = np.random.default_rng(13).standard_normal(4800)
    ir[:240] = 0.0
    ir[0] = 3.0
    eight = 0.5 * ir
    eight[0] = 0.0
    expected = 0.25 * float(np.sum(ir[240:3840] ** 2)) / float(np.sum(ir[:3840] ** 2))
    assert sf.lateral_fraction(ir, eight, 48000.0) == pytest.approx(expected, rel=1e-12, abs=0)


def test_complex_input_is_rejected() -> None:
    with pytest.raises(ValueError):
        sf.lateral_fraction(np.ones(4, complex), np.ones(4), 100.0)


def test_bounds_past_the_doubles() -> None:
    # ADR 0836: time * fs past the doubles is clipped to the length, as in C#; floor(inf) raised
    # OverflowError
    assert sf.lateral_fraction([1.0, 1.0], [1.0, 1.0], 1e300, start=0.0, stop=1e300) == 1.0
    assert sf.lateral_fraction([1.0, 1.0], [1.0, 1.0], 1e300, start=1e300, stop=1.5e300) == 0.0
