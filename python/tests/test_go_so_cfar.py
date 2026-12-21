"""Greatest-of and smallest-of CFAR (ADR 0700)."""

from __future__ import annotations

import math
from collections.abc import Callable
from typing import Any

import numpy as np
import pytest

import signalforge as sf


def test_greatest_of_with_pfa_one_sixth() -> None:
    # one cell a side: 2 / ((1 + a)(2 + a)) = 1/6, so a = 2; the ends have one side: a = 5
    power = [1.0, 1.0, 1.0, 5.0, 1.0, 1.0, 1.0]
    r = sf.go_cfar(power, 0, 1, 1 / 6)
    np.testing.assert_allclose(r.thresholds, [5, 2, 10, 2, 10, 2, 5], rtol=1e-14)
    np.testing.assert_array_equal(r.detections, [3])


def test_smallest_of_with_pfa_one_half() -> None:
    # one cell a side: 2 / (2 + a) = 1/2, so a = 2; the ends have one side: a = 1
    r = sf.so_cfar([1.0, 3.0, 1.0, 5.0, 1.0], 0, 1, 0.5)
    np.testing.assert_allclose(r.thresholds, [3, 2, 6, 2, 5], rtol=1e-14)
    np.testing.assert_array_equal(r.detections, [1, 3])


def test_two_cells_a_side_by_hand() -> None:
    # p = q = 2: greatest-of 2 (4/(2+a)^2 - 4/(4+a)^2 - 16/(4+a)^3) = 5/144 at a = 4, and
    # smallest-of 2 (4/(4+a)^2 + 16/(4+a)^3) = 3/16 at a = 4
    assert sf.go_cfar([1.0] * 9, 0, 2, 5 / 144).thresholds[4] == pytest.approx(4, rel=1e-14, abs=0)
    assert sf.so_cfar([1.0] * 9, 0, 2, 3 / 16).thresholds[4] == pytest.approx(4, rel=1e-14, abs=0)


def _probabilities(p: int, q: int, a: float) -> tuple[float, float]:
    # the closed forms, each side's whole probability less the smallest-of terms
    def terms(u: int, v: int) -> float:
        return math.fsum(
            math.comb(u + j - 1, j) * u**u * v**j / (u + v + a) ** (u + j) for j in range(v)
        )

    def whole(u: int) -> float:
        return float((u / (u + a)) ** u)

    so = terms(p, q) + terms(q, p)
    return whole(p) + whole(q) - so, so


@pytest.mark.parametrize(("op", "index"), [(sf.go_cfar, 0), (sf.so_cfar, 1)])
def test_multiplier_gives_pfa_at_every_cell(
    op: Callable[[list[float], int, int, float], sf.CfarDetection], index: int
) -> None:
    # with every training cell 1 the threshold is the multiplier; the sides shrink at the ends
    train, pfa = 3, 0.02
    r = op([1.0] * 11, 1, train, pfa)
    for n, alpha in enumerate(r.thresholds):
        p, q = min(max(n - 1, 0), train), min(max(9 - n, 0), train)
        if p == 0 or q == 0:
            assert alpha == pytest.approx((p + q) * (pfa ** (-1 / (p + q)) - 1), rel=1e-14, abs=0)
        else:
            assert _probabilities(p, q, alpha)[index] == pytest.approx(pfa, rel=1e-12, abs=0)


@pytest.mark.parametrize("op", [sf.go_cfar, sf.so_cfar])
def test_false_alarm_rate_in_exponential_noise(
    op: Callable[[np.ndarray, int, int, float], sf.CfarDetection],
) -> None:
    rng = np.random.default_rng(700)
    power = rng.exponential(3.0, 100_000)
    r = op(power, 2, 8, 0.01)
    assert abs(r.detections.size / power.size - 0.01) < 0.0015


def test_greatest_of_holds_at_a_clutter_edge_and_smallest_of_sees_close_targets() -> None:
    # a step of clutter: smallest-of takes the quiet side and fires on the step, greatest-of
    # does not; two targets four cells apart: greatest-of misses them, smallest-of finds both
    edge = [1.0] * 10 + [100.0] * 10
    assert sf.go_cfar(edge, 0, 4, 1e-3).detections.size == 0
    assert sf.so_cfar(edge, 0, 4, 1e-3).detections.size > 0
    close = [1.0] * 20
    close[8] = close[12] = 200.0
    np.testing.assert_array_equal(sf.so_cfar(close, 0, 4, 1e-3).detections, [8, 12])
    assert sf.go_cfar(close, 0, 4, 1e-3).detections.size == 0


@pytest.mark.parametrize("op", [sf.go_cfar, sf.so_cfar])
@pytest.mark.parametrize("shift", [1016, -1000, -1060])
def test_scaled_power_scales_the_thresholds(
    op: Callable[[np.ndarray, int, int, float], sf.CfarDetection], shift: int
) -> None:
    power = np.array([3.0, 2.0, 3.0, 2.0, 12.0, 2.0, 3.0, 2.0, 3.0])
    plain = op(power, 0, 2, 0.1)
    scaled = op(np.ldexp(power, shift), 0, 2, 0.1)
    np.testing.assert_array_equal(scaled.thresholds, np.ldexp(plain.thresholds, shift))
    np.testing.assert_array_equal(scaled.detections, plain.detections)


def test_huge_multipliers_in_a_scaled_down_record() -> None:
    # one cell a side: greatest-of's a solves 2/((1 + a)(2 + a)) = pfa, smallest-of's 2/(2 + a) =
    # pfa, above 2^1023 at pfa 2e-308; the ends, one-sided, take 1/pfa - 1 as cell-averaging
    # CFAR, which times 1.9 passes 2^1024 at the record's scale; the thresholds fit the doubles
    v = 1.9 * 2.0**-1000
    pfa = 1e-308
    r = sf.go_cfar([v] * 3, 0, 1, pfa)
    end, middle = (1 / pfa - 1) * v, (math.sqrt(2) / math.sqrt(pfa) - 1.5) * v
    np.testing.assert_allclose(r.thresholds, [end, middle, end], rtol=1e-13)
    pfa = 2e-308
    r = sf.so_cfar([v] * 3, 0, 1, pfa)
    end, middle = (1 / pfa - 1) * v, (2 / pfa - 2) * v
    np.testing.assert_allclose(r.thresholds, [end, middle, end], rtol=1e-13)


def test_subnormal_power_is_compared_at_scale() -> None:
    # greatest-of at pfa 1/2: a = (sqrt 17 - 3)/2 = 0.56; smallest-of at pfa 32/41: a = 9/16; so
    # cell 2's threshold in units of 2^-1074 is 3.93 or 3.94, which would round to 4, its power
    power = np.ldexp([7.0, 7.0, 4.0, 7.0, 7.0], -1074)
    np.testing.assert_array_equal(sf.go_cfar(power, 0, 1, 0.5).detections, [1, 2, 3])
    np.testing.assert_array_equal(sf.so_cfar(power, 0, 1, 32 / 41).detections, [0, 1, 2, 3, 4])


@pytest.mark.parametrize("op", [sf.go_cfar, sf.so_cfar])
@pytest.mark.parametrize(
    ("power", "guard", "train", "pfa"),
    [
        ([1.0] * 5, -1, 2, 0.1),
        ([1.0] * 5, 0, 0, 0.1),
        ([1.0] * 5, 0, 2, 1.0),
        ([1.0] * 5, 0, 2, 0.0),
        ([1.0] * 4, 0, 2, 0.1),
        ([1.0, -1.0, 1.0, 1.0, 1.0], 0, 2, 0.1),
        ([1.0, math.nan, 1.0, 1.0, 1.0], 0, 2, 0.1),
        ([1.0] * 3, 0, 1, 1e-320),
    ],
)
def test_bad_arguments_raise(
    op: Callable[[list[float], int, int, float], sf.CfarDetection],
    power: list[float],
    guard: int,
    train: int,
    pfa: float,
) -> None:
    with pytest.raises(ValueError):
        op(power, guard, train, pfa)


@pytest.mark.parametrize("name", ["go_cfar", "so_cfar"])
def test_one_sided_ends_are_cell_averaging(name: str) -> None:
    # exactly: the end cells, with no training cells on one side, take ca_cfar's sum (ADR 0700)
    power = np.random.default_rng(700).exponential(1.0, 60)
    r = getattr(sf, name)(power, 1, 20, 0.01)
    ca = sf.ca_cfar(power, 1, 20, 0.01)
    np.testing.assert_array_equal(r.thresholds[:2], ca.thresholds[:2])
    np.testing.assert_array_equal(r.thresholds[-2:], ca.thresholds[-2:])


@pytest.mark.parametrize("greatest", [True, False])
def test_two_sided_means_are_summed_in_order(greatest: bool) -> None:
    # exactly: on all ones the middle threshold is alpha itself, so each middle threshold is alpha
    # times the greater or smaller side's sum, added first to last, over its count (ADR 0700)
    op = sf.go_cfar if greatest else sf.so_cfar
    x = np.random.default_rng(700).exponential(40.0, 80)
    alpha = op(np.ones(80), 0, 16, 1e-3).thresholds[40]
    got = op(x, 0, 16, 1e-3).thresholds
    for n in range(16, 64):
        sides = [x[n - 16 : n], x[n + 1 : n + 17]]
        means = []
        for side in sides:
            total = 0.0
            for v in side:
                total += float(v)
            means.append(total / 16)
        assert got[n] == alpha * (max(means) if greatest else min(means)), n


@pytest.mark.parametrize(
    "detect",
    [
        lambda: sf.go_cfar([1.7e308] * 3, 0, 1, 1e-300),
        lambda: sf.so_cfar([1.7e308] * 3, 0, 1, 1e-300),
        lambda: sf.os_cfar([1.7e308] * 3, 0, 1, 1, 1e-300),
        lambda: sf.ca_cfar_2d(np.full((3, 3), 1.7e308), (0, 0), (1, 1), 1e-300),
        lambda: sf.os_cfar_2d(np.full((3, 3), 1.7e308), (0, 0), (1, 1), 1, 1e-300),
    ],
)
def test_a_threshold_past_the_doubles_is_inf_without_a_warning(
    detect: Callable[[], Any],
) -> None:
    # the warnings filter turns a RuntimeWarning into an error (ADR 0964)
    assert math.inf in np.asarray(detect().thresholds)
