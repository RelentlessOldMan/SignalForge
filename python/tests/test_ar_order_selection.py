"""AR order selection (conventions: AR order selection; ADR 0206)."""

from __future__ import annotations

import math

import numpy as np
import pytest
from numpy.typing import NDArray

import signalforge as sf


def test_picks_the_order_of_an_ar2_process() -> None:
    rng = np.random.default_rng(57)
    w = rng.standard_normal(5000)
    x = np.zeros(5000)
    for i in range(2, 5000):
        x[i] = 1.2 * x[i - 1] - 0.6 * x[i - 2] + w[i]
    s = sf.ar_order_selection(x, 10)
    assert s.aic_order == 2
    assert 2 <= s.fpe_order <= 4


def test_last_error_matches_the_burg_fit() -> None:
    x = np.random.default_rng(58).standard_normal(50) + 1j
    s = sf.ar_order_selection(x, 5)
    assert abs(s.errors[-1] - sf.burg(x, 5).error) <= 1e-12 * s.errors[-1]


def _ar2(n: int, seed: int) -> NDArray[np.float64]:
    w = np.random.default_rng(seed).standard_normal(n)
    x = np.zeros(n)
    for i in range(2, n):
        x[i] = 1.2 * x[i - 1] - 0.6 * x[i - 2] + w[i]
    out: NDArray[np.float64] = x / np.max(np.abs(x)) * 1.5
    return out


@pytest.mark.parametrize("shift", [1000, -900, -520])
def test_a_record_past_the_squares_selects_as_at_unit_scale(shift: int) -> None:
    # errors and FPE times 2^(2 shift): +inf, 0 or subnormal; the AIC shifted by N 2 shift ln 2,
    # still finite; the same orders (ADR 0686)
    x = _ar2(40, 59)
    base = sf.ar_order_selection(x, 5)
    assert base.fpe_order > 0 and base.aic_order > 0
    r = sf.ar_order_selection(np.ldexp(x, shift), 5)
    with np.errstate(over="ignore"):
        np.testing.assert_array_equal(r.errors, np.ldexp(base.errors, 2 * shift))
        np.testing.assert_array_equal(r.fpe, np.ldexp(base.fpe, 2 * shift))
    np.testing.assert_allclose(r.aic, base.aic + 40 * 2 * shift * math.log(2), rtol=1e-15)
    assert (r.fpe_order, r.aic_order) == (base.fpe_order, base.aic_order)


def test_a_normal_error_gives_the_aic_of_its_own_log() -> None:
    r = sf.ar_order_selection(np.ldexp(_ar2(40, 59), 300), 5)
    np.testing.assert_array_equal(r.aic, 40 * np.log(r.errors) + 2 * np.arange(6))
