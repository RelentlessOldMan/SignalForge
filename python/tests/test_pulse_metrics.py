"""Pulse metrics (ADR 0716)."""

from __future__ import annotations

import math

import numpy as np
import pytest

import signalforge as sf

TRAPEZOID = [0.0, 0.0, 1.0, 2.0, 2.0, 1.0, 0.0, 0.0]


def test_trapezoid_by_hand() -> None:
    # s = (0, 0, 1/2, 1, 1, 1/2, 0, 0): leading 10 %, 50 %, 90 % at 1.2, 2, 2.8; after the top at
    # 3, below 90 %, 50 %, 10 % at 4.2, 5, 5.8
    r = sf.pulse_metrics(TRAPEZOID, 1.0)
    assert r.rise_time == pytest.approx(1.6, abs=1e-15)
    assert r.fall_time == pytest.approx(1.6, abs=1e-15)
    assert (r.width, r.leading_edge, r.trailing_edge) == (3.0, 2.0, 5.0)


def test_gaussian_pulse() -> None:
    # exp(-t^2 / 2 sigma^2): width 2 sigma sqrt(2 ln 2); 10-90 % in sigma (sqrt(2 ln 10) -
    # sqrt(2 ln(10/9)))
    fs, sigma = 10_000.0, 0.05
    t = np.arange(-0.5, 0.5, 1 / fs)
    r = sf.pulse_metrics(np.exp(-(t**2) / (2 * sigma**2)), fs, base_level=0.0, top_level=1.0)
    edge = sigma * (math.sqrt(2 * math.log(10)) - math.sqrt(2 * math.log(10 / 9)))
    assert r.width == pytest.approx(2 * sigma * math.sqrt(2 * math.log(2)), rel=1e-6, abs=0)
    assert r.rise_time == pytest.approx(edge, rel=1e-5, abs=0)
    assert r.fall_time == pytest.approx(edge, rel=1e-5, abs=0)


def test_negative_pulse_mirrors() -> None:
    up = sf.pulse_metrics(TRAPEZOID, 4.0)
    down = sf.pulse_metrics([5.0 - 3.0 * v for v in TRAPEZOID], 4.0)
    assert (down.width, down.leading_edge, down.trailing_edge) == (
        up.width,
        up.leading_edge,
        up.trailing_edge,
    )
    assert down.rise_time == pytest.approx(up.rise_time, abs=1e-15)
    assert down.fall_time == pytest.approx(up.fall_time, abs=1e-15)


@pytest.mark.parametrize("p", [-1000, 1000])
def test_scaling_by_a_power_of_two_is_exact(p: int) -> None:
    a = sf.pulse_metrics(TRAPEZOID, 1.0)
    assert sf.pulse_metrics(np.ldexp(TRAPEZOID, p), 1.0) == a


def test_default_top_is_the_farthest_sample() -> None:
    # -3 is farther from 0 than 2: a negative pulse, s = (0, 1, 0, -2/3, 0)
    r = sf.pulse_metrics([0.0, -3.0, 0.0, 2.0, 0.0], 1.0)
    assert r.leading_edge == 0.5
    assert r.width == 1.0
    # a tie goes to the maximum: a positive pulse at 1
    t = sf.pulse_metrics([0.0, 2.0, 0.0, -2.0, 0.0], 1.0)
    assert (t.leading_edge, t.trailing_edge) == (0.5, 1.5)


def test_runt_is_not_measured() -> None:
    # never reaches 90 % of the given top: no rise, no trailing edge, no width
    r = sf.pulse_metrics([0.0, 0.6, 0.6, 0.0], 1.0, top_level=1.0)
    assert r.leading_edge == pytest.approx(5 / 6, abs=1e-15)
    for v in (r.rise_time, r.fall_time, r.width, r.trailing_edge):
        assert math.isnan(v)


def test_pulse_that_never_ends() -> None:
    r = sf.pulse_metrics([0.0, 1.0, 1.0, 0.7], 1.0)
    assert r.rise_time == pytest.approx(0.8, abs=1e-15)
    assert math.isnan(r.fall_time)
    assert math.isnan(r.width) and math.isnan(r.trailing_edge)


def test_starting_at_the_top() -> None:
    r = sf.pulse_metrics([1.0, 1.0, 0.0, 0.0], 1.0, base_level=0.0)
    assert (r.rise_time, r.leading_edge) == (0.0, 0.0)
    assert r.trailing_edge == 1.5


def test_differences_that_overflow_are_halved() -> None:
    big = math.ldexp(1.5, 1023)
    r = sf.pulse_metrics([-big, -big, big, big, -big], 1.0)
    assert (r.leading_edge, r.trailing_edge, r.width) == (1.5, 3.5, 2.0)


def test_a_segment_whose_span_overflows_is_interpolated() -> None:
    # fractions from 2^1023 to -2^1023 differ by 2^1024: every level is crossed half way along
    h = math.ldexp(1.0, 1023)
    r = sf.pulse_metrics([0.0, 1.0, h, -h], 1.0, top_level=1.0)
    assert (r.trailing_edge, r.fall_time, r.width) == (2.5, 0.0, 2.0)
    r = sf.pulse_metrics([0.0, -h, h, 0.0], 1.0, top_level=1.0)
    assert (r.leading_edge, r.rise_time, r.trailing_edge) == (1.5, 0.0, 3.0)


def test_excursion_beyond_the_double_range_raises() -> None:
    with pytest.raises(ValueError):
        sf.pulse_metrics([1e-320, 1e300, 2e-320], 1.0, top_level=2e-320)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"samples": [1.0], "sample_rate": 1.0},
        {"samples": [[0.0, 1.0]], "sample_rate": 1.0},
        {"samples": [0.0, math.nan, 0.0], "sample_rate": 1.0},
        {"samples": [0.0, 1.0j, 0.0], "sample_rate": 1.0},
        {"samples": [0.0, 1.0, 0.0], "sample_rate": 0.0},
        {"samples": [0.0, 1.0, 0.0], "sample_rate": math.inf},
        {"samples": [1.0, 1.0, 1.0], "sample_rate": 1.0},
        {"samples": [0.0, 1.0, 0.0], "sample_rate": 1.0, "top_level": 0.0},
        {"samples": [0.0, 1.0, 0.0], "sample_rate": 1.0, "base_level": math.nan},
        {"samples": [0.0, 1.0, 0.0], "sample_rate": 1.0, "top_level": math.inf},
        {"samples": [0.0, 1.0, 0.0], "sample_rate": 1.0, "low": 0.0},
        {"samples": [0.0, 1.0, 0.0], "sample_rate": 1.0, "low": 0.5},
        {"samples": [0.0, 1.0, 0.0], "sample_rate": 1.0, "mid": 0.9},
        {"samples": [0.0, 1.0, 0.0], "sample_rate": 1.0, "high": 1.5},
        {"samples": [0.0, 1.0, 0.0], "sample_rate": 1.0, "high": math.nan},
    ],
)
def test_bad_arguments_raise(kwargs: dict[str, object]) -> None:
    with pytest.raises(ValueError):
        sf.pulse_metrics(**kwargs)  # type: ignore[arg-type]
