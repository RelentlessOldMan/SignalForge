"""PLL FM demodulator (conventions: Analog modulation; ADR 0926)."""

import math

import numpy as np
import pytest

import signalforge as sf


def _message(n: int) -> np.ndarray:
    k = np.arange(n)
    return np.sin(2 * np.pi * k / 400) + 0.5 * np.cos(2 * np.pi * k / 170 + 1)


def test_kp_one_without_integrator_is_the_discriminator() -> None:
    y = sf.fm_modulate(_message(500), 900.0, 8000.0) * np.exp(0.4j)
    np.testing.assert_allclose(
        sf.fm_pll_demodulate(y, 900.0, 8000.0, 1.0, 0.0),
        sf.fm_demodulate(y, 900.0, 8000.0),
        rtol=0,
        atol=1e-12,
    )


def test_first_order_loop_closes_on_a_tone_geometrically() -> None:
    w, kp = 0.5, 0.2
    y = np.exp(1j * w * np.arange(60))
    got = sf.fm_pll_demodulate(y, 1.0, 2 * math.pi, kp, 0.0)
    np.testing.assert_allclose(got, w * (1 - (1 - kp) ** np.arange(60)), rtol=0, atol=1e-13)


def test_tracks_the_message_through_offset_and_noise() -> None:
    n, fd, fs = 6000, 500.0, 8000.0
    x = _message(n)
    offset = 0.02  # radians per sample
    y = sf.fm_modulate(x, fd, fs) * np.exp(1j * (offset * np.arange(n) + 2.0))
    rng = np.random.default_rng(5)
    y = y + 0.05 * (rng.standard_normal(n) + 1j * rng.standard_normal(n))
    kp, ki = sf.pi_loop_gains(0.08, 1 / math.sqrt(2), 1.0)
    got = sf.fm_pll_demodulate(y, fd, fs, kp, ki)
    want = x + offset / (2 * math.pi) / (fd / fs)
    err = got[1000:] - want[1000:]
    assert abs(err.mean()) < 0.01 and np.sqrt(np.mean(err**2)) < 0.3


def test_integrator_takes_up_a_carrier_offset() -> None:
    y = np.exp(1j * (0.3 * np.arange(400) + 1.0))
    got = sf.fm_pll_demodulate(y, 1.0, 2 * math.pi, 0.3, 0.05)
    np.testing.assert_allclose(got[300:], 0.3, rtol=0, atol=1e-9)


def test_a_zero_sample_keeps_the_integrator() -> None:
    got = sf.fm_pll_demodulate([1j, 0, 0], 1.0, 2 * math.pi, 0.5, 0.25)
    v = 0.25 * math.pi / 2
    np.testing.assert_allclose(got, [0.5 * math.pi / 2 + v, v, v], rtol=0, atol=1e-15)


def test_a_zero_sample_with_the_phase_in_the_third_quadrant_gives_no_error() -> None:
    # turning 0 back by -2 gives a real part of -0 + -0, and atan2(+0, -0) would be pi
    got = sf.fm_pll_demodulate([np.exp(-2j), 0, 0], 1.0, 2 * math.pi, 1.0, 0.0)
    np.testing.assert_array_equal(got, [-2.0, 0.0, 0.0])


def test_real_samples_and_scale_do_not_matter() -> None:
    y = sf.fm_modulate(_message(80), 300.0, 2000.0)
    a = sf.fm_pll_demodulate(y, 300.0, 2000.0, 0.4, 0.05)
    np.testing.assert_array_equal(sf.fm_pll_demodulate(y * 2.0**-1000, 300.0, 2000.0, 0.4, 0.05), a)
    np.testing.assert_array_equal(
        sf.fm_pll_demodulate([1.0, -2.0, 3.0], 1.0, 4.0, 0.5, 0.1),
        sf.fm_pll_demodulate([1 + 0j, -2, 3], 1.0, 4.0, 0.5, 0.1),
    )


def test_empty_in_empty_out() -> None:
    assert sf.fm_pll_demodulate([], 1.0, 2.0, 0.5, 0.1).shape == (0,)


@pytest.mark.parametrize(
    ("kwargs", "match"),
    [
        ({"deviation": 0.0}, "deviation"),
        ({"sample_rate": math.inf}, "sample_rate"),
        ({"kp": -1.0}, "kp"),
        ({"kp": math.nan}, "kp"),
        ({"ki": -1.0}, "ki"),
        ({"ki": math.inf}, "ki"),
        ({"samples": [1, math.nan]}, "samples"),
        ({"samples": [[1, 1j]]}, "samples"),
        ({"ki": 1e308, "samples": [np.exp(2j)]}, "past the doubles"),
    ],
)
def test_bad_arguments(kwargs: dict[str, object], match: str) -> None:
    args: dict[str, object] = {
        "samples": [1, 1j],
        "deviation": 1.0,
        "sample_rate": 4.0,
        "kp": 0.5,
        "ki": 0.1,
    } | kwargs
    with pytest.raises(ValueError, match=match):
        sf.fm_pll_demodulate(**args)  # type: ignore[arg-type]
