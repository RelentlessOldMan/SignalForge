"""The McIntosh evenness (ADR 0540)."""

from __future__ import annotations

import math

import numpy as np
import pytest

import signalforge as sf


def test_matches_the_euclidean_length() -> None:
    rng = np.random.default_rng(303)
    for n in range(2, 30):
        x = rng.random(n) * 10 + 0.1
        total = float(np.sum(x))
        e = sf.mcintosh_evenness(x)
        want = (total - float(np.linalg.norm(x))) / (total - total / math.sqrt(n))
        assert e == pytest.approx(want, rel=1e-12, abs=0)
        assert -1e-14 <= e <= 1 + 1e-14
        assert sf.mcintosh_evenness(0.01 * x) == pytest.approx(e, rel=1e-11, abs=0)
    assert sf.mcintosh_evenness([0.0, 7.0, 0.0]) == pytest.approx(0.0, abs=1e-15)
    assert sf.mcintosh_evenness([0.3] * 16) == pytest.approx(1.0, rel=1e-13, abs=0)


@pytest.mark.parametrize("bad", [[], [5.0], [1.0, -1.0], [0.0, 0.0], [1.0, np.inf], [[1.0, 2.0]]])
def test_rejects_bad_records(bad: list[float]) -> None:
    with pytest.raises(ValueError):
        sf.mcintosh_evenness(bad)


@pytest.mark.parametrize("scale", [1e-300, 1e-200, 1e-160, 1e160, 1e300])
def test_is_scale_free(scale: float) -> None:
    # ADR 0879: the squares overflowed to inf or underflowed to 0
    want = (5 - math.sqrt(11)) / (5 - 5 / math.sqrt(3))
    assert sf.mcintosh_evenness(np.array([1.0, 1.0, 3.0]) * scale) == pytest.approx(
        want, rel=1e-14, abs=0
    )


def test_a_total_past_the_doubles() -> None:
    assert sf.mcintosh_evenness([1.7976931348623157e308] * 16) == pytest.approx(
        1.0, rel=1e-14, abs=0
    )
