"""Results scaled back past the doubles are +-inf without NumPy's overflow warning (ADR 0685)."""

from __future__ import annotations

import warnings
from collections.abc import Callable

import numpy as np
import pytest
from numpy.typing import NDArray

import signalforge as sf

_rng = np.random.default_rng(1)
_walk = np.cumsum(np.sign(_rng.standard_normal(1024)))
_WALK = _walk / np.max(np.abs(_walk)) * 1.5e308
_SQUARE = np.tile([1.5e308] * 8 + [-1.5e308] * 8, 8)
_PAIRS = np.ldexp(np.array([1.0, 1.0, -1.0, -1.0] * 2), 1020)
_RAMP = np.ldexp(np.array([1.0, 2.0, 3.0, 5.0]), 540)

# each case: the call, its samples, and the power of 2 the result scales by when they scale by 2
CASES: dict[
    str, tuple[Callable[[NDArray[np.float64]], NDArray[np.float64]], NDArray[np.float64], int]
] = {
    "detrended_fluctuation": (
        lambda x: sf.detrended_fluctuation(x, [4, 16, 64, 256]).fluctuations,
        _WALK,
        1,
    ),
    "aggregated_variance": (lambda x: sf.aggregated_variance(x, [1, 2]).values, _PAIRS, 2),
    "teager_energy": (lambda x: sf.teager_energy(x), _RAMP, 2),
    "analytic_signal": (lambda x: sf.analytic_signal(x).imag, _SQUARE, 1),
}


@pytest.mark.parametrize("name", list(CASES))
def test_overflow_is_infinite_without_a_warning(name: str) -> None:
    f, x, power = CASES[name]
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        got = f(x)
    # the same samples times 2^-64, the result times 2^(64*power) back: exact while normal
    with np.errstate(over="ignore"):
        expected = np.ldexp(f(np.ldexp(x, -64)), 64 * power)
    assert np.any(np.isinf(got))
    np.testing.assert_array_equal(got, expected)
