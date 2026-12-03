"""Two-dimensional ordered-statistic CFAR (ADR 0705)."""

from __future__ import annotations

import math

import numpy as np
import pytest

import signalforge as sf


def full_count(guard: tuple[int, int], train: tuple[int, int]) -> int:
    pr, pc = guard[0] + train[0], guard[1] + train[1]
    return (2 * pr + 1) * (2 * pc + 1) - (2 * guard[0] + 1) * (2 * guard[1] + 1)


def training(
    power: np.ndarray, r: int, c: int, guard: tuple[int, int], train: tuple[int, int]
) -> list[float]:
    # the training cells from the definition: inside the window, outside the guard
    rows, cols = power.shape
    out = []
    for i in range(rows):
        for j in range(cols):
            di, dj = abs(i - r), abs(j - c)
            inside = di <= guard[0] + train[0] and dj <= guard[1] + train[1]
            if inside and not (di <= guard[0] and dj <= guard[1]):
                out.append(float(power[i, j]))
    return out


def test_smallest_of_eight_with_pfa_one_half() -> None:
    # rank 1 of 8: k = 1 everywhere, and 8 / (8 + a) = 1/2 gives a = 8 at an inner cell; a
    # corner has N = 3, k = ceil(3/8) = 1, 3 / (3 + a) = 1/2, a = 3
    power = np.full((5, 5), 2.0)
    power[1, 1] = 1.0
    power[2, 2] = 17.0
    r = sf.os_cfar_2d(power, (0, 0), (1, 1), 1, 0.5)
    assert r.thresholds.shape == (5, 5)
    assert r.thresholds[2, 2] == pytest.approx(8.0, rel=1e-14, abs=0)  # its smallest is the 1
    assert r.thresholds[2, 3] == pytest.approx(16.0, rel=1e-14, abs=0)
    assert r.thresholds[0, 4] == pytest.approx(6.0, rel=1e-14, abs=0)
    assert r.thresholds[0, 0] == pytest.approx(3.0, rel=1e-14, abs=0)  # its three include the 1
    np.testing.assert_array_equal(r.detections, [[2, 2]])


def test_largest_of_eight() -> None:
    # rank 8 of 8: the largest training cell, and an edge cell (N = 5) takes k = 5, its largest
    power = np.ones((5, 5))
    power[0, 2] = 3.0
    r = sf.os_cfar_2d(power, (0, 0), (1, 1), 8, 0.1)
    alpha8 = r.thresholds[3, 3]  # all its training cells are 1
    assert math.prod((8 - i) / (8 - i + alpha8) for i in range(8)) == pytest.approx(
        0.1, rel=1e-14, abs=0
    )
    assert r.thresholds[1, 1] == pytest.approx(3 * alpha8, rel=1e-15, abs=0)
    alpha5 = r.thresholds[4, 2]
    assert math.prod((5 - i) / (5 - i + alpha5) for i in range(5)) == pytest.approx(
        0.1, rel=1e-14, abs=0
    )
    assert r.thresholds[0, 1] == pytest.approx(3 * alpha5, rel=1e-15, abs=0)


@pytest.mark.parametrize(
    ("guard", "train", "rank", "shape"),
    [
        ((0, 0), (1, 1), 5, (5, 6)),
        ((1, 0), (1, 2), 12, (6, 7)),
        ((0, 2), (2, 0), 7, (9, 5)),
        ((1, 1), (0, 1), 2, (3, 8)),
        ((2, 1), (1, 1), 15, (7, 5)),
    ],
)
def test_matches_the_cell_by_cell_definition(
    guard: tuple[int, int], train: tuple[int, int], rank: int, shape: tuple[int, int]
) -> None:
    rng = np.random.default_rng(705)
    power = rng.exponential(1.0, shape)
    power[1, 2] = 50.0
    r = sf.os_cfar_2d(power, guard, train, rank, 0.05)
    full = full_count(guard, train)
    for i in range(shape[0]):
        for j in range(shape[1]):
            cells = sorted(training(power, i, j, guard, train))
            n = len(cells)
            k = -(-rank * n // full)
            # alpha from this cell's own N and k: the threshold over the k-th smallest gives pfa
            alpha = r.thresholds[i, j] / cells[k - 1]
            p = math.prod((n - m) / (n - m + alpha) for m in range(k))
            assert p == pytest.approx(0.05, rel=1e-13, abs=0), (i, j)
    want = np.argwhere(power > r.thresholds)
    np.testing.assert_array_equal(r.detections, want)


@pytest.mark.parametrize(("guard", "train", "rank"), [(1, 2, 3), (0, 3, 6), (2, 1, 1)])
def test_one_row_is_one_dimensional_cfar(guard: int, train: int, rank: int) -> None:
    rng = np.random.default_rng(7)
    power = rng.exponential(1.0, 20)
    power[9] = 30.0
    two = sf.os_cfar_2d(power[np.newaxis, :], (0, guard), (0, train), rank, 0.02)
    one = sf.os_cfar(power, guard, train, rank, 0.02)
    np.testing.assert_array_equal(two.thresholds[0], one.thresholds)
    np.testing.assert_array_equal(two.detections[:, 1], one.detections)
    np.testing.assert_array_equal(two.detections[:, 0], 0)


def test_false_alarm_rate_in_exponential_noise() -> None:
    rng = np.random.default_rng(705)
    power = rng.exponential(5.0, (300, 300))
    r = sf.os_cfar_2d(power, (1, 1), (2, 2), 18, 0.01)
    assert abs(r.detections.shape[0] / power.size - 0.01) < 0.0015


@pytest.mark.parametrize("shift", [1020, -1000, -1060])
def test_scaled_power_scales_the_thresholds(shift: int) -> None:
    # past 2^+-200 the power is taken at a power-of-2 scale and the thresholds scaled back
    # exactly, so in the subnormals alpha times a cell does not round
    power = np.full((5, 5), 3.0)
    power[::2, 1::2] = 2.0
    power[2, 2] = 4.0
    plain = sf.os_cfar_2d(power, (0, 0), (1, 1), 2, 0.5)
    scaled = sf.os_cfar_2d(np.ldexp(power, shift), (0, 0), (1, 1), 2, 0.5)
    np.testing.assert_array_equal(scaled.thresholds, np.ldexp(plain.thresholds, shift))
    np.testing.assert_array_equal(scaled.detections, plain.detections)


def test_subnormal_threshold_does_not_round_onto_its_cell() -> None:
    # in units of 2^-1074: training cells of 4 and alpha = 8 (1/pfa - 1) = 1.2, so the middle
    # cell's threshold is 4.8, below its 5; unscaled it would round to 5 and lose the detection
    power = np.full((5, 5), 4.0)
    power[2, 2] = 5.0
    r = sf.os_cfar_2d(np.ldexp(power, -1074), (0, 0), (1, 1), 1, 8 / 9.2)
    assert [2, 2] in r.detections.tolist()
    assert r.thresholds[2, 2] == math.ldexp(5.0, -1074)  # 4.8 units, rounded on the way out


@pytest.mark.parametrize("rank", [0, 9])
def test_rank_outside_the_full_window_raises(rank: int) -> None:
    with pytest.raises(ValueError, match="rank"):
        sf.os_cfar_2d(np.ones((3, 3)), (0, 0), (1, 1), rank, 0.1)


def test_rows_split_into_column_blocks_match_the_definition() -> None:
    # 122 training cells a window: the columns go in blocks of 2^16 // 122 = 537
    guard, train, rank = (0, 0), (1, 20), 61
    power = np.random.default_rng(6).exponential(1.0, (3, 1200))
    r = sf.os_cfar_2d(power, guard, train, rank, 0.05)
    full = full_count(guard, train)
    for i in range(3):
        for j in [0, 1, 19, 20, 535, 536, 537, 538, 1073, 1074, 1075, 1179, 1180, 1199]:
            cells = sorted(training(power, i, j, guard, train))
            n = len(cells)
            k = -(-rank * n // full)
            alpha = r.thresholds[i, j] / cells[k - 1]
            p = math.prod((n - m) / (n - m + alpha) for m in range(k))
            assert p == pytest.approx(0.05, rel=1e-12, abs=0), (i, j)


def test_memory_does_not_grow_with_the_row_times_the_window() -> None:
    # A row's 20001 windows of 122 cells are 19.5 MB; held at once, with a sorted copy, they
    # passed 39 MB. The map's own arrays are 0.5 MB each.
    import tracemalloc

    y = np.random.default_rng(3).exponential(size=(3, 20001))
    tracemalloc.start()
    try:
        sf.os_cfar_2d(y, (0, 0), (1, 20), 61, 1e-3)
        peak = tracemalloc.get_traced_memory()[1]
    finally:
        tracemalloc.stop()
    assert peak < 10e6


def test_all_zero_power_detects_nothing() -> None:
    r = sf.os_cfar_2d(np.zeros((3, 3)), (0, 0), (1, 1), 4, 0.1)
    np.testing.assert_array_equal(r.thresholds, np.zeros((3, 3)))
    assert r.detections.shape == (0, 2)


@pytest.mark.parametrize(
    ("power", "guard", "train", "rank", "pfa"),
    [
        (np.ones((3, 3)), (-1, 0), (1, 1), 1, 0.1),
        (np.ones((3, 3)), (0, -1), (1, 1), 1, 0.1),
        (np.ones((3, 3)), (0, 0), (0, 0), 1, 0.1),
        (np.ones((3, 3)), (0, 0), (-1, 1), 1, 0.1),
        (np.ones((3, 3)), (0, 0), (1, 1), 0, 0.1),
        (np.ones((3, 3)), (0, 0), (1, 1), 9, 0.1),
        (np.ones((3, 3)), (0, 0), (1, 1), 1.5, 0.1),
        (np.ones((3, 3)), (0, 0), (1, 1), 1, 0.0),
        (np.ones((3, 3)), (0, 0), (1, 1), 1, 1.0),
        (np.ones((3, 3)), (0, 0), (1, 1), 1, math.nan),
        (np.ones((2, 3)), (0, 0), (1, 1), 1, 0.1),
        (np.ones((3, 2)), (0, 0), (1, 1), 1, 0.1),
        (np.ones(9), (0, 0), (1, 1), 1, 0.1),
        (-np.ones((3, 3)), (0, 0), (1, 1), 1, 0.1),
        (np.full((3, 3), math.inf), (0, 0), (1, 1), 1, 0.1),
        (np.ones((3, 3), dtype=complex), (0, 0), (1, 1), 1, 0.1),
        (np.ones((3, 3)), (0, 0), (0, 1), 2, 1e-320),
    ],
)
def test_bad_arguments_raise(
    power: np.ndarray, guard: tuple[int, int], train: tuple[int, int], rank: float, pfa: float
) -> None:
    with pytest.raises(ValueError):
        sf.os_cfar_2d(power, guard, train, rank, pfa)  # type: ignore[arg-type]
