"""Clarity and definition (conventions: Clarity and definition; ADR 0172)."""

from __future__ import annotations

import math
import warnings

import numpy as np
import pytest

import signalforge as sf


def test_clarity_and_definition_agree() -> None:
    ir = np.random.default_rng(10).standard_normal(4000) * 0.999 ** np.arange(4000)
    d = sf.definition(ir, 8000.0)
    c50 = sf.clarity(ir, 8000.0, time=0.05)
    assert c50 == pytest.approx(10 * math.log10(d / (1 - d)), rel=1e-12, abs=0)


def test_a_faster_decay_is_clearer() -> None:
    n = np.arange(8000)
    assert sf.clarity(0.999**n, 8000.0) > sf.clarity(0.9999**n, 8000.0)


def test_bounds_past_the_doubles() -> None:
    # ADR 0836: time * fs past the doubles is clipped to the length, as in C#; floor(inf) raised
    # OverflowError
    assert sf.clarity([1.0, 1.0], 1e300, time=1e300) == math.inf
    assert sf.definition([1.0, 1.0], 1e300, time=1e300) == 1.0


def test_dynamic_range_past_the_squares() -> None:
    # ADR 0845: a square below the shared scale underflowed, and clarity gave +inf or -inf
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert sf.clarity([1.0, 1e-170], 1.0, time=1.0) == pytest.approx(3400, rel=1e-12, abs=0)
        assert sf.clarity([1e-170, 1.0], 1.0, time=1.0) == pytest.approx(-3400, rel=1e-12, abs=0)
        assert sf.clarity([1e300j, 1e-300], 1.0, time=1.0) == pytest.approx(12000, rel=1e-12, abs=0)
        assert sf.clarity([1e-300, 1e300j], 1.0, time=1.0) == pytest.approx(
            -12000, rel=1e-12, abs=0
        )
        assert sf.definition([1.0, 1e-170], 1.0, time=1.0) == 1.0
        assert sf.definition([1e-300, 1e300], 1.0, time=1.0) == 0.0
        assert sf.definition([1e300, 1e300, 1e300, 1e300], 1.0, time=1.0) == 0.25
        assert sf.definition([1e-300, 0.0], 1.0, time=1.0) == 1.0
        assert sf.definition([0.0, 1e-300], 1.0, time=1.0) == 0.0
