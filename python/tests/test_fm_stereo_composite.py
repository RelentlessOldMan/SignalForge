"""The FM stereo multiplex (conventions: Analog modulation; ADR 0928)."""

import math

import numpy as np
import pytest

import signalforge as sf

FP, FS = 19000.0, 228000.0  # 12 samples a pilot cycle


def test_coherent_products_return_the_sum_the_difference_and_the_pilot() -> None:
    n = 12 * 50
    left, right, p = np.full(n, 0.6), np.full(n, -0.2), 0.1
    y = sf.fm_stereo_composite(left, right, FP, FS, p)
    theta = 2 * np.pi * np.arange(n) / 12
    assert abs(y.mean() - 0.9 * 0.2) < 1e-14
    assert abs((2 * y * np.sin(2 * theta)).mean() - 0.9 * 0.4) < 1e-14
    assert abs((2 * y * np.sin(theta)).mean() - p) < 1e-14


def test_by_hand_at_an_eighth_of_the_rate() -> None:
    h = math.sqrt(0.5)
    y = sf.fm_stereo_composite([1.0] * 8, [0.0] * 8, 6000.0, 48000.0, 0.2)
    s1 = np.array([0, h, 1, h, 0, -h, -1, -h])
    s2 = np.array([0, 1, 0, -1] * 2)
    np.testing.assert_allclose(y, 0.8 * (0.5 + 0.5 * s2) + 0.2 * s1, rtol=0, atol=1e-15)


def test_left_and_right_swap_flips_the_subcarrier_only() -> None:
    rng = np.random.default_rng(5)
    left, right = rng.uniform(-1, 1, 100), rng.uniform(-1, 1, 100)
    a = sf.fm_stereo_composite(left, right, FP, 192000.0, 0.0)
    b = sf.fm_stereo_composite(right, left, FP, 192000.0, 0.0)
    n = np.arange(100)
    s2 = np.sin(4 * np.pi * (FP / 192000.0) * n)
    np.testing.assert_allclose(a + b, left + right, atol=1e-14)
    np.testing.assert_allclose(a - b, (left - right) * s2, atol=1e-12)


def test_peak_stays_within_one() -> None:
    rng = np.random.default_rng(6)
    left, right = rng.uniform(-1, 1, 2000), rng.uniform(-1, 1, 2000)
    assert np.abs(sf.fm_stereo_composite(left, right, FP, 192000.0, 0.1)).max() <= 1.0


def test_pilot_frequency_reduces_by_the_rate() -> None:
    x = np.linspace(-1, 1, 30)
    np.testing.assert_allclose(sf.fm_stereo_composite(x, -x, FP + 4 * FS, FS, 0.1),
                               sf.fm_stereo_composite(x, -x, FP, FS, 0.1), atol=1e-12)  # fmt: skip


def test_a_huge_pilot_frequency_takes_its_exact_remainder() -> None:
    # 2^1000 mod 3/8 = 2^-3 (2^1003 mod 3) = 1/4, so nu = 2/3 and theta = 0, -2 pi/3, 2 pi/3
    y = sf.fm_stereo_composite([0.0] * 3, [0.0] * 3, 2.0**1000, 0.375, 0.5)
    r = math.sqrt(3) / 4
    np.testing.assert_allclose(y, [0, -r, r], rtol=0, atol=1e-15)


def test_a_long_record_keeps_the_phase_exact() -> None:
    # nu = 7/8: theta is a multiple of pi/4 after reducing k = 7n/8 by its nearest integer
    n = 100000
    y = sf.fm_stereo_composite(np.zeros(n), np.zeros(n), 7000.0, 8000.0, 0.5)
    h = math.sqrt(0.5)
    want = 0.5 * np.array([0, -h, -1, -h, 0, h, 1, h] * (n // 8))
    np.testing.assert_allclose(y, want, rtol=0, atol=1e-15)


def test_huge_channels_do_not_overflow() -> None:
    y = sf.fm_stereo_composite([1.7e308, -1.7e308], [1.7e308, 1.7e308], 6000.0, 48000.0, 0.0)
    assert np.isfinite(y).all()
    assert y[0] == 1.7e308


def test_empty_in_empty_out() -> None:
    assert sf.fm_stereo_composite([], [], FP, FS, 0.1).shape == (0,)


@pytest.mark.parametrize(
    ("kwargs", "match"),
    [
        ({"right": [0.3]}, "same length"),
        ({"left": [0.1, math.nan]}, "left"),
        ({"right": [math.inf, 0.0]}, "right"),
        ({"left": [[0.1, 0.2]]}, "left"),
        ({"right": [1j, 0]}, "right"),
        ({"pilot_frequency": 0.0}, "pilot_frequency"),
        ({"pilot_frequency": -1.0}, "pilot_frequency"),
        ({"sample_rate": math.inf}, "sample_rate"),
        ({"sample_rate": 0.0}, "sample_rate"),
        ({"pilot_level": 1.0}, "pilot_level"),
        ({"pilot_level": -0.1}, "pilot_level"),
        ({"pilot_level": math.nan}, "pilot_level"),
    ],
)
def test_bad_arguments(kwargs: dict[str, object], match: str) -> None:
    args: dict[str, object] = {
        "left": [0.1, 0.2],
        "right": [0.3, -0.1],
        "pilot_frequency": FP,
        "sample_rate": FS,
        "pilot_level": 0.1,
    }
    with pytest.raises(ValueError, match=match):
        sf.fm_stereo_composite(**(args | kwargs))  # type: ignore[arg-type]
