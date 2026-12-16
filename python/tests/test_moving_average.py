"""Moving average (ADR 0241)."""

from __future__ import annotations

import numpy as np

import signalforge as sf


def test_matches_convolution() -> None:
    x = np.random.default_rng(16).standard_normal(300)
    y = sf.moving_average(x, 25)
    want = np.convolve(x, np.ones(25) / 25)[:300]
    assert np.allclose(y, want, rtol=0, atol=1e-13)


def test_complex_stays_complex() -> None:
    y = sf.moving_average(np.array([1 + 1j, 3 - 1j]), 2)
    assert np.iscomplexobj(y)
    assert y[1] == 2 + 0j


def test_a_window_whose_sum_overflows() -> None:
    # ADR 0878: the sum overflowed though the mean fits
    x = 1.7976931348623157e308
    assert sf.moving_average([x] * 5, 4).tolist() == [x / 4, x / 2, x * 0.75, x, x]
    y = sf.moving_average(np.array([1.5e308 + 1j, 1.5e308 - 1.5e308j]), 2)
    assert y[1] == 1.5e308 - 0.75e308j
