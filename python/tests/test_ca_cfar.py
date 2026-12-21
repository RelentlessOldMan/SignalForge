"""Cell-averaging CFAR (ADR 0697)."""

from __future__ import annotations

import math

import numpy as np
import pytest

import signalforge as sf


def test_one_target_with_pfa_one_sixteenth() -> None:
    # pfa = 1/16 and four training cells: 16^(1/4) - 1 = 1, so the threshold is the training sum
    power = [1.0, 1.0, 1.0, 1.0, 9.0, 1.0, 1.0, 1.0, 1.0]
    r = sf.ca_cfar(power, 0, 2, 1 / 16)
    assert r.thresholds[4] == pytest.approx(4.0, rel=1e-15, abs=0)
    assert r.thresholds[2] == pytest.approx(12.0, rel=1e-15, abs=0)
    np.testing.assert_array_equal(r.detections, [4])
    assert r.detections.dtype == np.int64


def test_ends_use_the_cells_inside_the_record() -> None:
    # cell 0 has only its right side, x[1] and x[2]: N = 2 and 16^(1/2) - 1 = 3
    power = [1.0, 2.0, 0.5, 1.0, 1.0]
    r = sf.ca_cfar(power, 0, 2, 1 / 16)
    assert r.thresholds[0] == pytest.approx(3 * 2.5, rel=1e-15, abs=0)
    # cell 1 has x[0] on the left and x[2], x[3] on the right: N = 3
    assert r.thresholds[1] == pytest.approx((16 ** (1 / 3) - 1) * 2.5, rel=1e-15, abs=0)


def test_guard_cells_keep_a_wide_target_out_of_its_own_training() -> None:
    power = [1.0, 1.0, 1.0, 8.0, 8.0, 1.0, 1.0, 1.0]
    without = sf.ca_cfar(power, 0, 2, 1 / 16)
    with_guard = sf.ca_cfar(power, 1, 2, 1 / 16)
    assert 3 not in without.detections
    np.testing.assert_array_equal(with_guard.detections, [3, 4])


def test_false_alarm_rate_in_exponential_noise() -> None:
    # independent exponential noise of any level: P(x > T) = pfa at every cell
    rng = np.random.default_rng(697)
    power = rng.exponential(5.0, 200_000)
    r = sf.ca_cfar(power, 2, 8, 0.01)
    assert abs(r.detections.size / power.size - 0.01) < 0.0015


@pytest.mark.parametrize("shift", [1020, -1000, -1060])
def test_scaled_power_scales_the_thresholds(shift: int) -> None:
    # past 2^+-200 the sums are taken at a power-of-2 scale, so near 2^1023 they do not overflow
    power = np.array([3.0, 2.0, 3.0, 2.0, 12.0, 2.0, 3.0, 2.0, 3.0])
    plain = sf.ca_cfar(power, 0, 2, 0.5)
    scaled = sf.ca_cfar(np.ldexp(power, shift), 0, 2, 0.5)
    np.testing.assert_array_equal(scaled.thresholds, np.ldexp(plain.thresholds, shift))
    np.testing.assert_array_equal(scaled.detections, plain.detections)


def test_subnormal_power_is_compared_at_scale() -> None:
    # in units of 2^-1074, cell 4's threshold (2^(1/4) - 1) 21 = 3.97 would round to 4, its own
    # power, and cell 8's 4.56 to 5; taken at scale, every cell stays above its threshold
    power = np.array([5.0, 5.0, 5.0, 5.0, 4.0, 5.0, 6.0, 5.0, 5.0])
    r = sf.ca_cfar(np.ldexp(power, -1074), 0, 2, 0.5)
    np.testing.assert_array_equal(r.detections, range(9))


def test_all_zero_power_detects_nothing() -> None:
    r = sf.ca_cfar([0.0] * 5, 0, 2, 0.1)
    np.testing.assert_array_equal(r.thresholds, [0.0] * 5)
    assert r.detections.size == 0


def test_tiny_pfa_gives_huge_thresholds_while_they_fit() -> None:
    # one training cell at the ends: 1/pfa - 1 = 1e300; two in the middle: 2 (1e150 - 1)
    r = sf.ca_cfar([1.0] * 3, 0, 1, 1e-300)
    np.testing.assert_allclose(r.thresholds, [1e300, 2e150, 1e300], rtol=1e-13)


def test_huge_threshold_of_a_scaled_down_record_is_finite() -> None:
    # one training cell at the ends: (1/pfa - 1) 1.9 2^-1000 is about 1.8e7, though at the scale
    # the record is taken (its 1.9) the product passes 2^1024; unscaled, 1.9e308 is past the doubles
    pfa = 1e-308
    r = sf.ca_cfar([1.9 * 2.0**-1000] * 3, 0, 1, pfa)
    end = (1 / pfa - 1) * (1.9 * 2.0**-1000)
    middle = 2 * (1 / math.sqrt(pfa) - 1) * (1.9 * 2.0**-1000)
    np.testing.assert_allclose(r.thresholds, [end, middle, end], rtol=1e-13)
    # +inf without a RuntimeWarning, an error under the warnings filter (ADR 0964)
    assert sf.ca_cfar([1.9] * 3, 0, 1, pfa).thresholds[0] == math.inf


@pytest.mark.parametrize(
    ("power", "guard", "train", "pfa"),
    [
        ([1.0] * 5, -1, 2, 0.1),
        ([1.0] * 5, 0, 0, 0.1),
        ([1.0] * 5, 0, 2, 0.0),
        ([1.0] * 5, 0, 2, 1.0),
        ([1.0] * 5, 0, 2, math.nan),
        ([1.0] * 4, 0, 2, 0.1),
        ([1.0] * 6, 1, 2, 0.1),
        ([1.0, -1.0, 1.0, 1.0, 1.0], 0, 2, 0.1),
        ([1.0, math.inf, 1.0, 1.0, 1.0], 0, 2, 0.1),
        ([1.0 + 1j] * 5, 0, 2, 0.1),
        ([[1.0] * 5], 0, 2, 0.1),
        ([1.0] * 3, 0, 1, 1e-320),
    ],
)
def test_bad_arguments_raise(power: list[float], guard: int, train: int, pfa: float) -> None:
    with pytest.raises(ValueError):
        sf.ca_cfar(power, guard, train, pfa)


@pytest.mark.parametrize("op", ["ca", "os", "go", "so", "ca_2d", "os_2d"])
def test_subnormal_training_sum_scales_back_exactly(op: str) -> None:
    # cell 0's one training cell is 3 x 2^-1074, so its threshold is (1/pfa - 1) 3 x 2^-1074,
    # near 1.5e-293: the multiplier's mantissa times the sum would be subnormal and round there
    s, pfa = math.ldexp(3.0, -1074), 1e-30
    x = [0.0, s, 0.0, 0.0, 1.0]
    if op == "ca":
        got = sf.ca_cfar(x, 0, 1, pfa).thresholds[0]
    elif op == "os":
        got = sf.os_cfar(x, 0, 1, 1, pfa).thresholds[0]
    elif op == "go":
        got = sf.go_cfar(x, 0, 1, pfa).thresholds[0]
    elif op == "so":
        got = sf.so_cfar(x, 0, 1, pfa).thresholds[0]
    elif op == "ca_2d":
        got = sf.ca_cfar_2d([x], (0, 0), (0, 1), pfa).thresholds[0, 0]
    else:
        got = sf.os_cfar_2d([x], (0, 0), (0, 1), 1, pfa).thresholds[0, 0]
    assert float(got) == pytest.approx((1 / pfa - 1) * s, rel=1e-13, abs=0)
