"""State levels by the histogram mode (ADR 0717)."""

from __future__ import annotations

import math

import numpy as np
import pytest

import signalforge as sf


def test_hand_example() -> None:
    # bins 0.1 wide: 0, 0.02 and 0.03 in bin 0, 0.97, 0.98, 0.99 and 1 in bin 9
    r = sf.state_levels([0.0, 0.02, 0.03, 0.45, 1.0, 0.97, 0.98, 0.99], bins=10)
    assert r == sf.StateLevels(low=0.05, high=0.95)


def test_noisy_square_wave() -> None:
    rng = np.random.default_rng(1)
    x = np.repeat([0.0, 1.0, 0.0, 1.0, 0.0], 2000) + rng.normal(0.0, 0.02, 10000)
    r = sf.state_levels(x)
    width = (x.max() - x.min()) / 100
    assert abs(r.low) < 2 * width
    assert abs(r.high - 1.0) < 2 * width


def test_ties_go_outward() -> None:
    # bins 1/4 wide: 0, 0 in bin 0 and 0.3, 0.3 in bin 1 tie low; 0.6, 0.6 and 1, 1 tie high
    r = sf.state_levels([0.0, 0.0, 0.3, 0.3, 0.6, 0.6, 1.0, 1.0], bins=4)
    assert (r.low, r.high) == (0.125, 0.875)


def test_odd_bins_leave_out_the_middle() -> None:
    # the three samples at 1.5 are in the middle bin, which is in neither half
    r = sf.state_levels([0.0, 1.5, 1.5, 1.5, 3.0], bins=3)
    assert r.low == pytest.approx(0.5, rel=1e-15, abs=0)
    assert r.high == pytest.approx(2.5, rel=1e-15, abs=0)


def test_mirror_swaps_the_levels() -> None:
    # away from the bin edges, which are closed below and open above
    x = [0.0, 0.13, 0.15, 0.55, 0.83, 0.85, 0.94, 1.0]
    r, m = sf.state_levels(x, bins=10), sf.state_levels([-v for v in x], bins=10)
    assert m.low == pytest.approx(-r.high, rel=1e-15, abs=0)
    assert m.high == pytest.approx(-r.low, rel=1e-15, abs=0)


def test_a_span_that_overflows_is_halved() -> None:
    big = math.ldexp(1.5, 1023)
    r = sf.state_levels([-big, -big, 0.25 * big, big], bins=4)
    assert (r.low, r.high) == (-0.75 * big, 0.75 * big)


def test_mean_hand_example() -> None:
    # lower half: 3 samples in bin 0 and 1 in bin 4, mean of 2k + 1 is 12/4, so c = 3/20; upper:
    # 4 samples in bin 9, c = 19/20
    x = [0.0, 0.02, 0.03, 0.45, 1.0, 0.97, 0.98, 0.99]
    r = sf.state_levels(x, bins=10, method="mean")
    assert r == sf.StateLevels(low=0.15, high=0.95)


def test_mean_leaves_out_the_middle_bin() -> None:
    # bins 0.2 wide: 0 and 0.1 in bin 0, 0.3 in 1, 0.5 in the middle bin 2, 0.7 in 3, 0.95 and 1
    # in 4: c = (2 + 3)/30 and (7 + 18)/30
    r = sf.state_levels([0.0, 0.1, 0.3, 0.5, 0.7, 0.95, 1.0], bins=5, method="mean")
    assert r.low == pytest.approx(1 / 6, rel=1e-15, abs=0)
    assert r.high == pytest.approx(5 / 6, rel=1e-15, abs=0)


def test_mean_of_one_bin_is_the_mode() -> None:
    x = [0.0, 0.02, 0.03, 0.97, 1.0]
    assert sf.state_levels(x, bins=10, method="mean") == sf.state_levels(x, bins=10)


def test_mean_span_that_overflows() -> None:
    big = 1.5 * 2.0**1023
    # bins of width big/2: -big in bin 0 twice and -big/4 in 1, c = 5/24, so -7/12 big; big in
    # bin 3
    r = sf.state_levels([-big, -big, -0.25 * big, big], bins=4, method="mean")
    assert r.low == pytest.approx(-7 / 12 * big, rel=1e-15, abs=0)
    assert r.high == 0.75 * big


def test_two_samples() -> None:
    assert sf.state_levels([3.0, -1.0], bins=2) == sf.StateLevels(low=0.0, high=2.0)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"samples": [1.0, 1.0, 1.0]},
        {"samples": [1.0]},
        {"samples": []},
        {"samples": [[0.0, 1.0]]},
        {"samples": [0.0, math.nan, 1.0]},
        {"samples": [0.0, math.inf]},
        {"samples": [0.0, 1j]},
        {"samples": [0.0, 1.0], "bins": 1},
        {"samples": [0.0, 1.0], "bins": 2.5},
        {"samples": [0.0, 1.0], "method": "median"},
    ],
)
def test_rejects_bad_arguments(kwargs: dict[str, object]) -> None:
    with pytest.raises(ValueError):
        sf.state_levels(**kwargs)  # type: ignore[arg-type]
