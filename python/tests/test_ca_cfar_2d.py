"""Two-dimensional cell-averaging CFAR (ADR 0704)."""

from __future__ import annotations

import math

import numpy as np
import pytest

import signalforge as sf


def reference(
    power: np.ndarray, guard: tuple[int, int], train: tuple[int, int], pfa: float
) -> np.ndarray:
    # the training cells cell by cell from the definition: inside the window, outside the guard
    rows, cols = power.shape
    out = np.empty((rows, cols))
    for r in range(rows):
        for c in range(cols):
            s, n = 0.0, 0
            for i in range(rows):
                for j in range(cols):
                    di, dj = abs(i - r), abs(j - c)
                    inside = di <= guard[0] + train[0] and dj <= guard[1] + train[1]
                    if inside and not (di <= guard[0] and dj <= guard[1]):
                        s += float(power[i, j])
                        n += 1
            out[r, c] = math.expm1(-math.log(pfa) / n) * s
    return out


def test_one_target_with_pfa_two_to_minus_eight() -> None:
    # eight training cells round an inner cell; 256^(1/8) - 1 = 1, so its threshold is their sum
    power = np.ones((5, 5))
    power[2, 2] = 9.0
    r = sf.ca_cfar_2d(power, (0, 0), (1, 1), 2.0**-8)
    assert r.thresholds.shape == (5, 5)
    assert r.thresholds[2, 2] == pytest.approx(8.0, rel=1e-15, abs=0)
    assert r.thresholds[1, 1] == pytest.approx(16.0, rel=1e-15, abs=0)  # the 9 is one of its eight
    # a corner has three: 2^(8/3) - 1 times 3
    assert r.thresholds[0, 0] == pytest.approx((2 ** (8 / 3) - 1) * 3, rel=1e-15, abs=0)
    np.testing.assert_array_equal(r.detections, [[2, 2]])
    assert r.detections.dtype == np.int64


def test_guard_cells_keep_a_wide_target_out_of_its_own_training() -> None:
    power = np.ones((7, 7))
    power[3:5, 3:5] = 8.0
    without = sf.ca_cfar_2d(power, (0, 0), (1, 1), 2.0**-8)
    with_guard = sf.ca_cfar_2d(power, (1, 1), (1, 1), 2.0**-8)
    assert len(without.detections) == 0
    np.testing.assert_array_equal(with_guard.detections, [[3, 3], [3, 4], [4, 3], [4, 4]])


@pytest.mark.parametrize(
    ("guard", "train", "shape"),
    [
        ((0, 0), (1, 1), (5, 6)),
        ((1, 0), (1, 2), (6, 7)),
        ((0, 2), (2, 0), (9, 5)),
        ((1, 1), (0, 1), (3, 8)),
        ((2, 1), (1, 1), (7, 5)),
    ],
)
def test_matches_the_cell_by_cell_definition(
    guard: tuple[int, int], train: tuple[int, int], shape: tuple[int, int]
) -> None:
    rng = np.random.default_rng(704)
    power = rng.exponential(1.0, shape)
    power[1, 2] = 50.0
    r = sf.ca_cfar_2d(power, guard, train, 0.05)
    want = reference(power, guard, train, 0.05)
    np.testing.assert_allclose(r.thresholds, want, rtol=1e-14, atol=0)
    np.testing.assert_array_equal(r.detections, np.argwhere(power > want))


@pytest.mark.parametrize(("guard", "train"), [(1, 2), (0, 3), (2, 1), (1, 20)])
def test_one_row_is_one_dimensional_cfar(guard: int, train: int) -> None:
    # exactly: both sum each side in order (ADR 0704); train 20 is past NumPy's pairwise blocks
    power = np.random.default_rng(7).exponential(1.0, 60)
    power[9] = 30.0
    two = sf.ca_cfar_2d(power[None, :], (0, guard), (0, train), 0.02)
    one = sf.ca_cfar(power, guard, train, 0.02)
    np.testing.assert_array_equal(two.thresholds[0], one.thresholds)
    np.testing.assert_array_equal(two.detections[:, 1], one.detections)
    np.testing.assert_array_equal(two.detections[:, 0], 0)


def test_false_alarm_rate_in_exponential_noise() -> None:
    # independent exponential noise of any level: P(x > T) = pfa at every cell
    rng = np.random.default_rng(704)
    power = rng.exponential(5.0, (300, 300))
    r = sf.ca_cfar_2d(power, (1, 1), (2, 2), 0.01)
    assert abs(len(r.detections) / power.size - 0.01) < 0.0015


@pytest.mark.parametrize("shift", [1021, -1000, -1060])
def test_scaled_power_scales_the_thresholds(shift: int) -> None:
    # past 2^+-200 the sums are taken at a power-of-2 scale, so eight cells of 2 or 3 x 2^1021,
    # summing past 2^1024, do not overflow
    power = np.full((5, 5), 3.0)
    power[::2, 1::2] = 2.0
    power[2, 2] = 4.0
    plain = sf.ca_cfar_2d(power, (0, 0), (1, 1), 0.5)
    scaled = sf.ca_cfar_2d(np.ldexp(power, shift), (0, 0), (1, 1), 0.5)
    np.testing.assert_array_equal(scaled.thresholds, np.ldexp(plain.thresholds, shift))
    np.testing.assert_array_equal(scaled.detections, plain.detections)


def test_huge_threshold_of_a_scaled_down_map_is_finite() -> None:
    # one training cell at the ends of each row: (1/pfa - 1) 1.9 2^-1000 is about 1.8e7, though
    # at the scale the map is taken (its 1.9) the product passes 2^1024; unscaled, it is past the
    # doubles
    pfa = 1e-308
    r = sf.ca_cfar_2d([[1.9 * 2.0**-1000] * 3] * 2, (0, 0), (0, 1), pfa)
    end = (1 / pfa - 1) * (1.9 * 2.0**-1000)
    middle = 2 * (1 / math.sqrt(pfa) - 1) * (1.9 * 2.0**-1000)
    np.testing.assert_allclose(r.thresholds, [[end, middle, end]] * 2, rtol=1e-13)
    with np.errstate(over="ignore"):
        assert sf.ca_cfar_2d([[1.9] * 3], (0, 0), (0, 1), pfa).thresholds[0, 0] == math.inf


def test_all_zero_power_detects_nothing() -> None:
    r = sf.ca_cfar_2d(np.zeros((3, 3)), (0, 0), (1, 1), 0.1)
    np.testing.assert_array_equal(r.thresholds, np.zeros((3, 3)))
    assert r.detections.shape == (0, 2)


@pytest.mark.parametrize(
    ("power", "guard", "train", "pfa"),
    [
        (np.ones((3, 3)), (-1, 0), (1, 1), 0.1),
        (np.ones((3, 3)), (0, -1), (1, 1), 0.1),
        (np.ones((3, 3)), (0, 0), (0, 0), 0.1),
        (np.ones((3, 3)), (0, 0), (-1, 1), 0.1),
        (np.ones((3, 3)), (0, 0), (1, 1), 0.0),
        (np.ones((3, 3)), (0, 0), (1, 1), 1.0),
        (np.ones((3, 3)), (0, 0), (1, 1), math.nan),
        (np.ones((2, 3)), (0, 0), (1, 1), 0.1),
        (np.ones((3, 2)), (0, 0), (1, 1), 0.1),
        (np.ones((5, 4)), (1, 1), (1, 1), 0.1),
        (np.ones(9), (0, 0), (1, 1), 0.1),
        (np.ones((3, 3, 3)), (0, 0), (1, 1), 0.1),
        (np.full((3, 3), -1.0), (0, 0), (1, 1), 0.1),
        (np.full((3, 3), math.inf), (0, 0), (1, 1), 0.1),
        (np.full((3, 3), 1 + 1j), (0, 0), (1, 1), 0.1),
        (np.ones((3, 3)), (0,), (1, 1), 0.1),
        (np.ones((3, 3)), (0, 0), (1, 1, 1), 0.1),
        (np.ones((3, 3)), (0.5, 0), (1, 1), 0.1),
        (np.ones((3, 3)), (0, 0), (0, 1), 1e-320),
    ],
)
def test_bad_arguments_raise(
    power: np.ndarray, guard: tuple[int, ...], train: tuple[int, ...], pfa: float
) -> None:
    with pytest.raises(ValueError):
        sf.ca_cfar_2d(power, guard, train, pfa)  # type: ignore[arg-type]
