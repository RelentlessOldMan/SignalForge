"""Delta coefficients (conventions: Delta coefficients; ADR 0158)."""

from __future__ import annotations

import numpy as np
import pytest

import signalforge as sf


@pytest.mark.parametrize("width", [1, 2, 3])
def test_ramp_interior_is_the_slope(width: int) -> None:
    t = np.arange(20.0)
    d = sf.delta(np.column_stack([0.5 * t - 3, -2 * t]), width)
    assert d[width:-width] == pytest.approx(np.tile([0.5, -2.0], (20 - 2 * width, 1)))


def test_constant_gives_zeros_and_delta_is_linear() -> None:
    assert np.all(sf.delta(np.full((5, 3), 4.0)) == 0)
    rng = np.random.default_rng(2)
    a, b = rng.standard_normal((9, 4)), rng.standard_normal((9, 4))
    assert sf.delta(2 * a + b) == pytest.approx(2 * sf.delta(a) + sf.delta(b), abs=1e-12)


def test_rejects_ragged_frames() -> None:
    with pytest.raises(ValueError):
        sf.delta([[1.0, 2.0], [3.0]])


@pytest.mark.parametrize("width", [2, 50_000])
def test_two_frames_give_three_over_two_times_two_width_plus_one(width: int) -> None:
    # frames 0 and 1, the edges repeated: each row sums n for n = 1..W over
    # 2 sum n^2 = W(W + 1)(2W + 1)/3, so 3/(2(2W + 1)), every sum a whole number below 2^53
    expected = 3 / (2 * (2 * width + 1))
    assert sf.delta([[0.0], [1.0]], width).ravel().tolist() == [expected, expected]


def test_frames_near_the_largest_double_scale_through() -> None:
    # ADR 0829: a difference passed the doubles, though every delta is finite
    c = np.array([[1.5, -1.0], [-1.5, 1.0], [1.0, 0.5], [0.25, -1.75]])
    assert np.array_equal(sf.delta(np.ldexp(c, 1023)), np.ldexp(sf.delta(c), 1023))
