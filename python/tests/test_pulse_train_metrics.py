"""Pulse train metrics: edges, period, width and duty cycle (ADR 0718)."""

from __future__ import annotations

import math

import numpy as np
import pytest

import signalforge as sf


def test_hand_example() -> None:
    # mid-level crossings at 1.5 and 5.5 up, 3.5 and 7.5 down
    r = sf.pulse_train_metrics([0, 0, 1, 1, 0, 0, 1, 1, 0, 0], 1.0, base_level=0.0, top_level=1.0)
    assert r.rising_edges.tolist() == [1.5, 5.5]
    assert r.falling_edges.tolist() == [3.5, 7.5]
    assert (r.period, r.width, r.duty_cycle) == (4.0, 2.0, 0.5)


def test_levels_default_to_the_state_levels() -> None:
    # levels 0.005 and 0.995 put the mid level at 0.5, as with 0 and 1
    r = sf.pulse_train_metrics([0, 0, 1, 1, 0, 0, 1, 1, 0, 0], 2.0)
    assert r.rising_edges.tolist() == pytest.approx([0.75, 2.75], rel=1e-15)
    assert r.falling_edges.tolist() == pytest.approx([1.75, 3.75], rel=1e-15)
    assert r.duty_cycle == pytest.approx(0.5, rel=1e-15)


def test_hysteresis_ignores_chatter() -> None:
    # crossings at 5/6 and 2.5 before the top, the later one is the edge; 5 + 5/6 and 7 + 1/6
    # down, the later one before the low level is the edge
    x = [0.0, 0.6, 0.4, 0.6, 1.0, 1.0, 0.4, 0.6, 0.0]
    r = sf.pulse_train_metrics(x, 1.0, base_level=0.0, top_level=1.0)
    assert r.rising_edges.tolist() == [2.5]
    assert r.falling_edges.tolist() == pytest.approx([7 + 1 / 6], rel=1e-15)
    assert r.width == pytest.approx(7 + 1 / 6 - 2.5, rel=1e-15)
    assert math.isnan(r.period)
    assert math.isnan(r.duty_cycle)


def test_starting_high_skips_the_first_fall() -> None:
    r = sf.pulse_train_metrics([1, 1, 0, 0, 1, 1, 0, 0, 1], 1.0, base_level=0.0, top_level=1.0)
    assert r.falling_edges.tolist() == [1.5, 5.5]
    assert r.rising_edges.tolist() == [3.5, 7.5]
    assert (r.period, r.width, r.duty_cycle) == (4.0, 2.0, 0.5)


def test_negative_pulses() -> None:
    r = sf.pulse_train_metrics([0, -1, -1, 0, 0, -1, -1, 0], 1.0, base_level=0.0, top_level=-1.0)
    assert r.rising_edges.tolist() == [0.5, 4.5]
    assert r.falling_edges.tolist() == [2.5, 6.5]
    assert r.duty_cycle == 0.5


def test_on_the_low_level_is_not_below_it() -> None:
    # 0.1 is not below the low level, so the rebound and its fall at 3 + 1/6 are the edge
    r = sf.pulse_train_metrics([0.0, 1.0, 0.1, 0.6, 0.0], 1.0, base_level=0.0, top_level=1.0)
    assert r.falling_edges.tolist() == pytest.approx([3 + 1 / 6], rel=1e-15)


def test_on_the_high_level_has_reached_it() -> None:
    r = sf.pulse_train_metrics([0.0, 0.9, 0.5, 0.0], 1.0, base_level=0.0, top_level=1.0)
    assert r.rising_edges.tolist() == pytest.approx([5 / 9], rel=1e-15)
    assert r.falling_edges.tolist() == [2.0]


def test_starting_on_the_mid_level_is_high() -> None:
    r = sf.pulse_train_metrics([0.5, 1.0, 0.0, 0.0, 1.0, 0.0], 1.0, base_level=0.0, top_level=1.0)
    assert r.falling_edges.tolist() == [1.5, 4.5]
    assert r.rising_edges.tolist() == [3.5]


def test_one_level_given() -> None:
    # the other is the state level, 0.005 or 0.995, so the mid level moves off 0.5
    x = [0, 0, 1, 1, 0, 0]
    base = sf.pulse_train_metrics(x, 1.0, base_level=0.0)
    assert base.rising_edges.tolist() == pytest.approx([1.4975], rel=1e-15)
    top = sf.pulse_train_metrics(x, 1.0, top_level=1.0)
    assert top.rising_edges.tolist() == pytest.approx([1.5025], rel=1e-15)


def test_runts_are_not_pulses() -> None:
    r = sf.pulse_train_metrics([0, 0.8, 0, 0.8, 0], 1.0, base_level=0.0, top_level=1.0)
    assert r.rising_edges.shape == (0,)
    assert r.falling_edges.shape == (0,)
    assert math.isnan(r.period)
    assert math.isnan(r.width)


def test_quarter_duty_cycle() -> None:
    one = [0.0] * 6 + [1.0] * 2
    r = sf.pulse_train_metrics(one * 10, 8.0, base_level=0.0, top_level=1.0)
    assert len(r.rising_edges) == 10
    assert len(r.falling_edges) == 9
    assert r.period == 1.0
    assert r.width == 0.25
    assert r.duty_cycle == 0.25


def test_noisy_train() -> None:
    rng = np.random.default_rng(2)
    x = np.tile(np.repeat([0.0, 1.0, 0.0, 0.0], 50), 20) + rng.normal(0.0, 0.03, 4000)
    r = sf.pulse_train_metrics(x, 1000.0)
    assert len(r.rising_edges) == 20
    assert r.period == pytest.approx(0.2, abs=1e-3)
    assert r.duty_cycle == pytest.approx(0.25, abs=0.01)


def test_span_overflow() -> None:
    big = 1.5 * 2.0**1023
    x = [-big, big, big, -big, -big, big]
    r = sf.pulse_train_metrics(x, 1.0, base_level=-big, top_level=big)
    assert r.rising_edges.tolist() == [0.5, 4.5]
    assert r.falling_edges.tolist() == [2.5]
    assert (r.period, r.width) == (4.0, 2.0)


def test_flat_record_with_levels_given() -> None:
    r = sf.pulse_train_metrics([0.0, 0.0, 0.0], 1.0, base_level=0.0, top_level=1.0)
    assert r.rising_edges.shape == (0,)


@pytest.mark.parametrize(
    ("x", "kw"),
    [
        ([0.0], {}),
        ([0.0, 0.0, 0.0], {}),
        ([0.0, 0.0, 0.0], {"top_level": 1.0}),
        ([0.0, math.nan, 1.0], {}),
        ([0.0, math.inf, 1.0], {}),
        ([0.0, 1.0], {"base_level": 1.0, "top_level": 1.0}),
        ([0.0, 1.0], {"base_level": math.nan}),
        ([0.0, 1.0], {"low": 0.0}),
        ([0.0, 1.0], {"mid": 0.1}),
        ([0.0, 1.0], {"high": 1.5}),
        ([[0.0, 1.0]], {}),
    ],
)
def test_bad_arguments(x: list[float], kw: dict[str, float]) -> None:
    with pytest.raises(ValueError):
        sf.pulse_train_metrics(x, 1.0, **kw)


@pytest.mark.parametrize("fs", [0.0, -1.0, math.inf, math.nan])
def test_bad_sample_rate(fs: float) -> None:
    with pytest.raises(ValueError):
        sf.pulse_train_metrics([0.0, 1.0], fs)
