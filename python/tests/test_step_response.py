"""Step response (ADR 0714)."""

from __future__ import annotations

import math
from typing import Any

import numpy as np
import pytest

import signalforge as sf


def test_first_order_lag() -> None:
    # 1 - exp(-t/tau) sampled finely: rise tau ln 9, settling tau ln 50, no overshoot
    fs, tau = 100_000.0, 0.01
    t = np.arange(20_000) / fs
    r = sf.step_response(1.0 - np.exp(-t / tau), fs, final=1.0)
    assert r.rise_time == pytest.approx(tau * math.log(9), rel=1e-6, abs=0)
    assert r.settling_time == pytest.approx(tau * math.log(50), rel=1e-6, abs=0)
    assert r.overshoot == 0.0
    assert r.undershoot == 0.0


def test_ramp_is_interpolated_between_samples() -> None:
    r = sf.step_response([0.0, 0.25, 0.5, 0.75, 1.0], 2.0)
    assert r.rise_time == pytest.approx(3.2 / 2.0, rel=1e-15, abs=0)
    assert r.settling_time == pytest.approx(3.92 / 2.0, rel=1e-15, abs=0)


def test_mirror_and_offset_give_the_same_metrics() -> None:
    x = np.array([0.0, 0.3, 0.9, 1.2, 0.95, 1.05, 1.0])
    up = sf.step_response(x, 10.0)
    down = sf.step_response(5.0 - 2.0 * x, 10.0)
    assert down.rise_time == pytest.approx(up.rise_time, rel=1e-14, abs=0)
    assert down.settling_time == pytest.approx(up.settling_time, rel=1e-14, abs=0)
    assert down.overshoot == pytest.approx(up.overshoot, rel=1e-14, abs=0)
    assert down.peak == 5.0 - 2.0 * 1.2
    assert down.peak_time == up.peak_time == 0.3


@pytest.mark.parametrize("p", [-1000, 1000])
def test_scaling_by_a_power_of_two_is_exact(p: int) -> None:
    x = np.array([0.0, 0.3, 0.9, 1.2, 0.95, 1.05, 1.0])
    a, b = sf.step_response(x, 10.0), sf.step_response(np.ldexp(x, p), 10.0)
    assert (b.rise_time, b.settling_time, b.overshoot) == (
        a.rise_time,
        a.settling_time,
        a.overshoot,
    )
    assert b.peak == math.ldexp(a.peak, p)


def test_unreached_levels_are_nan() -> None:
    r = sf.step_response([0.0, 0.2, 0.4], 1.0, final=1.0)
    assert math.isnan(r.rise_time)
    assert math.isnan(r.settling_time)


@pytest.mark.parametrize(
    ("samples", "kwargs"),
    [
        ([1.0], {}),
        ([[0.0, 1.0]], {}),
        ([0.0, math.inf], {}),
        ([0.0, 1.0j], {}),
        (["0", "1"], {}),
        ([1.0, 1.0], {}),
        ([0.0, 1.0], {"final": 0.0}),
        ([0.0, 1.0], {"initial": math.nan}),
        ([0.0, 1.0], {"final": math.inf}),
        ([0.0, 1.0], {"settling_band": 0.0}),
        ([0.0, 1.0], {"settling_band": math.inf}),
        ([0.0, 1.0], {"rise_low": 0.0}),
        ([0.0, 1.0], {"rise_low": 0.5, "rise_high": 0.5}),
        ([0.0, 1.0], {"rise_high": 1.01}),
        ([0.0, 1.0], {"rise_high": math.nan}),
        ([0.0, 1.0], {"initial": True}),
    ],
)
def test_bad_arguments_raise(samples: list[Any], kwargs: dict[str, Any]) -> None:
    with pytest.raises(ValueError):
        sf.step_response(samples, 1.0, **kwargs)


@pytest.mark.parametrize("rate", [0.0, -1.0, math.inf, math.nan])
def test_bad_sample_rate_raises(rate: float) -> None:
    with pytest.raises(ValueError):
        sf.step_response([0.0, 1.0], rate)


def test_excursion_beyond_the_double_range_raises() -> None:
    # 1e300 is 1e620 steps from 1e-320: the fraction is not a double
    with pytest.raises(ValueError):
        sf.step_response([1e-320, 1e300, 2e-320], 1.0)


def test_a_segment_whose_span_overflows_is_interpolated() -> None:
    # fractions -1.5 2^1023 then 2^1023: the band edge 1 - 2^1023 is a fifth of the way along
    h = math.ldexp(1.0, 1023)
    r = sf.step_response([0.0, -1.5 * h, h, 1.0], 1.0, settling_band=h)
    assert r.settling_time == pytest.approx(1.2, rel=1e-15, abs=0)
    r = sf.step_response([0.0, -1.5 * h, h, 1.0], 1.0)
    assert r.rise_time == 0.0


def test_differences_that_overflow_are_halved() -> None:
    big = 1.5 * 2.0**1023
    r = sf.step_response([-big, -big, 0.0, big, 1.25 * big, big], 1.0)
    assert (r.overshoot, r.peak, r.peak_time) == (0.125, 1.25 * big, 4.0)
    assert r.rise_time == pytest.approx(1.6, rel=1e-15, abs=0)
