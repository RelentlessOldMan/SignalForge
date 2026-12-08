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
    assert r.rising_edges.tolist() == pytest.approx([0.75, 2.75], rel=1e-15, abs=0)
    assert r.falling_edges.tolist() == pytest.approx([1.75, 3.75], rel=1e-15, abs=0)
    assert r.duty_cycle == pytest.approx(0.5, rel=1e-15, abs=0)


def test_hysteresis_ignores_chatter() -> None:
    # crossings at 5/6 and 2.5 before the top, the later one is the edge; 5 + 5/6 and 7 + 1/6
    # down, the later one before the low level is the edge
    x = [0.0, 0.6, 0.4, 0.6, 1.0, 1.0, 0.4, 0.6, 0.0]
    r = sf.pulse_train_metrics(x, 1.0, base_level=0.0, top_level=1.0)
    assert r.rising_edges.tolist() == [2.5]
    assert r.falling_edges.tolist() == pytest.approx([7 + 1 / 6], rel=1e-15, abs=0)
    assert r.width == pytest.approx(7 + 1 / 6 - 2.5, rel=1e-15, abs=0)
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
    assert r.falling_edges.tolist() == pytest.approx([3 + 1 / 6], rel=1e-15, abs=0)


def test_on_the_high_level_has_reached_it() -> None:
    r = sf.pulse_train_metrics([0.0, 0.9, 0.5, 0.0], 1.0, base_level=0.0, top_level=1.0)
    assert r.rising_edges.tolist() == pytest.approx([5 / 9], rel=1e-15, abs=0)
    assert r.falling_edges.tolist() == [2.0]


def test_starting_on_the_mid_level_is_high() -> None:
    r = sf.pulse_train_metrics([0.5, 1.0, 0.0, 0.0, 1.0, 0.0], 1.0, base_level=0.0, top_level=1.0)
    assert r.falling_edges.tolist() == [1.5, 4.5]
    assert r.rising_edges.tolist() == [3.5]


def test_one_level_given() -> None:
    # the other is the state level, 0.005 or 0.995, so the mid level moves off 0.5
    x = [0, 0, 1, 1, 0, 0]
    base = sf.pulse_train_metrics(x, 1.0, base_level=0.0)
    assert base.rising_edges.tolist() == pytest.approx([1.4975], rel=1e-15, abs=0)
    top = sf.pulse_train_metrics(x, 1.0, top_level=1.0)
    assert top.rising_edges.tolist() == pytest.approx([1.5025], rel=1e-15, abs=0)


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


def test_rise_and_fall_times_of_the_hand_square_wave() -> None:
    # each edge crosses 1/10 one tenth of a sample after it starts and 9/10 nine tenths
    r = sf.pulse_train_metrics(
        [0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0], 1.0, base_level=0.0, top_level=1.0
    )
    np.testing.assert_allclose(r.rise_times, [0.8, 0.8], rtol=1e-15)
    np.testing.assert_allclose(r.fall_times, [0.8, 0.8], rtol=1e-15)


def test_rise_and_fall_times_of_unequal_ramps() -> None:
    # rises from 0 + 2/5 to 2 + 3/5 and from 6 + 4/5 to 9 + 1/5 samples; falls from 4 + 4/15 to
    # 5 + 21/25 and from 10 + 2/15 to 11 + 3/5
    x = [0.0, 0.25, 0.75, 1.0, 1.0, 0.625, 0.0, 0.125, 0.5, 0.875, 1.0, 0.25, 0.0]
    r = sf.pulse_train_metrics(x, 3.0, base_level=0.0, top_level=1.0)
    np.testing.assert_allclose(r.rise_times, [2.2 / 3, 2.4 / 3], rtol=1e-14)
    np.testing.assert_allclose(r.fall_times, [118 / 75 / 3, 22 / 15 / 3], rtol=1e-14)


def test_transition_starts_at_the_last_crossing_of_the_near_level() -> None:
    # the dip to 0.05 goes back below 1/10, so the rise starts at its crossing, 2 + 1/5, and ends
    # at 3 + 6/7; the fall's rebound to 0.6 stays below 9/10, so it starts at 5 + 1/6 and ends at
    # 7 + 5/6
    r = sf.pulse_train_metrics(
        [0.0, 0.3, 0.05, 0.3, 1.0, 1.0, 0.4, 0.6, 0.0], 1.0, base_level=0.0, top_level=1.0
    )
    np.testing.assert_allclose(r.rise_times, [58 / 35], rtol=1e-14)
    np.testing.assert_allclose(r.fall_times, [8 / 3], rtol=1e-14)


@pytest.mark.parametrize(
    ("x", "rises", "falls"),
    [([0.6, 0.0, 1.0, 0.0], [0.8], [math.nan, 0.8]), ([0.3, 1.0, 0.0], [math.nan], [0.8])],
)
def test_an_edge_already_under_way_at_the_start_has_no_transition_time(
    x: list[float], rises: list[float], falls: list[float]
) -> None:
    r = sf.pulse_train_metrics(x, 1.0, base_level=0.0, top_level=1.0)
    np.testing.assert_allclose(r.rise_times, rises, rtol=1e-15)
    np.testing.assert_allclose(r.fall_times, falls, rtol=1e-15)


@pytest.mark.parametrize(
    ("x", "rises", "falls"),
    [
        # on 1/10 is not below it: the rise left the low region at or before the first sample
        ([0.1, 1.0, 0.0], [math.nan], [0.8]),
        # on 9/10 has reached it: the fall leaves it during the next sample, 8/9 of a sample
        ([0.9, 0.0], [], [8 / 9]),
        # a sample on 1/10 partway up: the rise starts there, at 1, and reaches 9/10 at 1 + 8/9
        ([0.0, 0.1, 1.0, 0.0], [8 / 9], [0.8]),
    ],
)
def test_samples_on_the_transition_levels(
    x: list[float], rises: list[float], falls: list[float]
) -> None:
    r = sf.pulse_train_metrics(x, 1.0, base_level=0.0, top_level=1.0)
    np.testing.assert_allclose(r.rise_times, rises, rtol=1e-15)
    np.testing.assert_allclose(r.fall_times, falls, rtol=1e-15)


def test_transition_times_of_a_falling_pulse() -> None:
    # pulses from 3 down to -1 at 4 Hz, each edge one sample long
    r = sf.pulse_train_metrics(
        [3.0, 3.0, -1.0, -1.0, 3.0, 3.0], 4.0, base_level=3.0, top_level=-1.0
    )
    np.testing.assert_allclose(r.rise_times, [0.2], rtol=1e-15)
    np.testing.assert_allclose(r.fall_times, [0.2], rtol=1e-15)


def test_flat_record_with_levels_given() -> None:
    r = sf.pulse_train_metrics([0.0, 0.0, 0.0], 1.0, base_level=0.0, top_level=1.0)
    assert r.rising_edges.shape == (0,)
    assert r.rise_times.shape == (0,)
    assert r.fall_times.shape == (0,)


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
