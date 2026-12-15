"""Gaussian pulse-shaping taps (conventions: Pulse shaping, Gaussian taps; ADR 0863)."""

from __future__ import annotations

import math

import numpy as np
import pytest

from signalforge import gaussian_taps


@pytest.mark.parametrize(
    ("bt", "sps", "span"), [(0.3, 4, 4), (0.5, 1, 2), (0.25, 8, 6), (2.0, 3, 2)]
)
def test_unit_sum_symmetric_peak_in_the_middle(bt: float, sps: int, span: int) -> None:
    h = gaussian_taps(bt, sps, span)
    assert h.dtype == np.float64
    assert h.size == span * sps + 1
    assert math.isclose(float(np.sum(h)), 1, abs_tol=1e-15)
    assert np.array_equal(h, h[::-1])
    assert int(np.argmax(h)) == span * sps // 2


@pytest.mark.parametrize("bt", [0.2, 0.3, 0.5, 1.0])
def test_bt_is_the_3db_bandwidth(bt: float) -> None:
    sps = 32
    h = gaussian_taps(bt, sps, 16)
    t = (np.arange(h.size) - (h.size - 1) / 2) / sps
    # the transform at f = BT symbol rates is 1/sqrt(2) of its value at 0
    assert math.isclose(
        float(np.sum(h * np.cos(2 * math.pi * bt * t))), math.sqrt(0.5), abs_tol=1e-9
    )


def test_by_hand() -> None:
    e = math.exp(-2 * math.pi**2 * 0.25 / math.log(2))
    expected = np.array([e, 1, e]) / (1 + 2 * e)
    assert np.allclose(gaussian_taps(0.5, 1, 2), expected, atol=1e-15, rtol=0)
    # a filter far wider than a symbol leaves one tap
    assert gaussian_taps(1e200, 2, 2).tolist() == [0, 0, 1, 0, 0]


@pytest.mark.parametrize(
    ("bt", "sps", "span", "name"),
    [
        (0.0, 4, 4, "bt"),
        (-0.3, 4, 4, "bt"),
        (math.inf, 4, 4, "bt"),
        (math.nan, 4, 4, "bt"),
        (1e308, 4, 4, "bt"),
        (0.3, 0, 4, "samples_per_symbol"),
        (0.3, 4, 3, "span_symbols"),
        (0.3, 4, 0, "span_symbols"),
    ],
)
def test_bad_arguments(bt: float, sps: int, span: int, name: str) -> None:
    with pytest.raises(ValueError, match=name):
        gaussian_taps(bt, sps, span)
