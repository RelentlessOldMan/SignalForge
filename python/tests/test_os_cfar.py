"""Ordered-statistic CFAR (ADR 0699)."""

from __future__ import annotations

import math

import numpy as np
import pytest

import signalforge as sf


def test_largest_of_two_with_pfa_one_sixth() -> None:
    # N = 2, k = 2: 2 / ((2 + a)(1 + a)) = 1/6, so a = 2; the ends have N = 1, k = 1: a = 5
    power = [1.0, 1.0, 1.0, 5.0, 1.0, 1.0, 1.0]
    r = sf.os_cfar(power, 0, 1, 2, 1 / 6)
    np.testing.assert_allclose(r.thresholds, [5, 2, 10, 2, 10, 2, 5], rtol=1e-14)
    np.testing.assert_array_equal(r.detections, [3])


def test_smallest_of_two_with_pfa_one_half() -> None:
    # N = 2, k = 1: 2 / (2 + a) = 1/2, so a = 2; the ends have N = 1, k = 1: a = 1
    r = sf.os_cfar([1.0, 3.0, 1.0, 5.0, 1.0], 0, 1, 1, 0.5)
    np.testing.assert_allclose(r.thresholds, [3, 2, 6, 2, 5], rtol=1e-14)
    np.testing.assert_array_equal(r.detections, [1, 3])


def test_multiplier_gives_pfa_at_every_cell() -> None:
    # with every training cell 1 the threshold is the multiplier; the rank shrinks at the ends
    train, rank, pfa = 2, 3, 0.05
    r = sf.os_cfar([1.0] * 9, 0, train, rank, pfa)
    for n, alpha in enumerate(r.thresholds):
        big_n = min(n, train) + min(8 - n, train)
        k = -(-rank * big_n // (2 * train))
        p = math.prod((big_n - i) / (big_n - i + alpha) for i in range(k))
        assert p == pytest.approx(pfa, rel=1e-14, abs=0)


def test_false_alarm_rate_in_exponential_noise() -> None:
    rng = np.random.default_rng(699)
    power = rng.exponential(3.0, 100_000)
    r = sf.os_cfar(power, 2, 8, 12, 0.01)
    assert abs(r.detections.size / power.size - 0.01) < 0.0015


@pytest.mark.parametrize("shift", [1020, -1000, -1060])
def test_scaled_power_scales_the_thresholds(shift: int) -> None:
    power = np.array([3.0, 2.0, 3.0, 2.0, 12.0, 2.0, 3.0, 2.0, 3.0])
    plain = sf.os_cfar(power, 0, 2, 3, 0.1)
    scaled = sf.os_cfar(np.ldexp(power, shift), 0, 2, 3, 0.1)
    np.testing.assert_array_equal(scaled.thresholds, np.ldexp(plain.thresholds, shift))
    np.testing.assert_array_equal(scaled.detections, plain.detections)


def test_multiplier_above_two_to_1023_in_a_scaled_down_record() -> None:
    # one training cell at the ends: k = 1 and a = 1/pfa - 1 = 1e308, above 2^1023; two in the
    # middle, k = 2: (a + 1)(a + 2) = 2/pfa; the thresholds a 1.9 * 2.0**-1000 fit the doubles
    pfa = 1e-308
    v = 1.9 * 2.0**-1000
    r = sf.os_cfar([v] * 3, 0, 1, 2, pfa)
    end = (1 / pfa - 1) * v
    middle = (math.sqrt(2) / math.sqrt(pfa) - 1.5) * v  # the root, to 1e-154 relative
    np.testing.assert_allclose(r.thresholds, [end, middle, end], rtol=1e-13)
    r2 = sf.os_cfar_2d([[v] * 3], (0, 0), (0, 1), 2, pfa)
    np.testing.assert_array_equal(r2.thresholds[0], r.thresholds)


def test_subnormal_power_is_compared_at_scale() -> None:
    # pfa 1/2, N = 2, k = 2: a = (sqrt 17 - 3)/2 = 0.56, so cell 2's threshold in units of
    # 2^-1074 is 3.93, which would round to 4, its own power
    r = sf.os_cfar(np.ldexp([7.0, 7.0, 4.0, 7.0, 7.0], -1074), 0, 1, 2, 0.5)
    np.testing.assert_array_equal(r.detections, [1, 2, 3])


@pytest.mark.parametrize(
    ("power", "guard", "train", "rank", "pfa"),
    [
        ([1.0] * 5, 0, 2, 0, 0.1),
        ([1.0] * 5, 0, 2, 5, 0.1),
        ([1.0] * 5, -1, 2, 2, 0.1),
        ([1.0] * 5, 0, 0, 1, 0.1),
        ([1.0] * 5, 0, 2, 2, 1.0),
        ([1.0] * 4, 0, 2, 2, 0.1),
        ([1.0, -1.0, 1.0, 1.0, 1.0], 0, 2, 2, 0.1),
        ([1.0] * 3, 0, 1, 1, 1e-320),
    ],
)
def test_bad_arguments_raise(
    power: list[float], guard: int, train: int, rank: int, pfa: float
) -> None:
    with pytest.raises(ValueError):
        sf.os_cfar(power, guard, train, rank, pfa)


@pytest.mark.parametrize(("k", "pfa"), [(5, 1e-2), (5, 1e-3), (6, 1e-6), (7, 1e-3)])
def test_multiplier_sum_is_added_in_order(k: int, pfa: float) -> None:
    # exactly: alpha bisected as the conventions say, its log1p terms added first to last, as C#
    # does; math.fsum gave a different last bit at each of these
    def over(a: float) -> bool:
        total = 0.0
        for i in range(k):
            total += math.log1p(a / (16 - i))
        return total > -math.log(pfa)

    lo, hi = 0.0, 1.0
    while not over(hi):
        lo, hi = hi, 2 * hi
    while lo < lo + (hi - lo) / 2 < hi:
        mid = lo + (hi - lo) / 2
        lo, hi = (lo, mid) if over(mid) else (mid, hi)
    assert sf.os_cfar(np.ones(33), 0, 8, k, pfa).thresholds[16] == hi
