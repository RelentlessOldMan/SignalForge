"""ICC(3,1) (ADR 0381)."""

from __future__ import annotations

import numpy as np
import pytest

import signalforge as sf


def test_the_spearman_brown_step_gives_cronbach_alpha() -> None:
    rng = np.random.default_rng(107)
    rows = rng.standard_normal(25) + rng.standard_normal((4, 25))
    icc = sf.icc_consistency(rows)
    assert 4 * icc / (1 + 3 * icc) == pytest.approx(sf.cronbach_alpha(rows), abs=1e-12)


def test_does_not_change_with_an_offset_per_rater() -> None:
    rng = np.random.default_rng(108)
    rows = rng.standard_normal((3, 20))
    shifted = rows + np.array([[4.0], [-1.0], [0.5]])
    assert sf.icc_consistency(shifted) == pytest.approx(sf.icc_consistency(rows), abs=1e-12)


@pytest.mark.parametrize("shift", [1020, -1000, -1060])
def test_scaled_ratings_give_the_same_value(shift: int) -> None:
    # a ratio of variances: ratings times a power of 2 give the same value, here past the
    # doubles once squared or summed, and below the normals once squared (ADR 0693)
    ratings = np.array([[1.0, 2.0, 3.0, 4.0], [2.0, 1.0, 4.0, 3.0], [1.0, 3.0, 2.0, 5.0]])
    assert sf.icc_consistency(np.ldexp(ratings, shift)) == sf.icc_consistency(ratings)


def test_rejects_ragged_rows() -> None:
    with pytest.raises(ValueError):
        sf.icc_consistency([[1.0, 2.0, 3.0], [1.0, 2.0]])
