"""Rényi entropy (ADR 0353)."""

from __future__ import annotations

import math

import numpy as np
import pytest

import signalforge as sf


def test_falls_with_the_order() -> None:
    x = np.random.default_rng(59).standard_normal(2000)
    got = [sf.renyi_entropy(x, a) for a in [0.0, 0.5, 1.0, 2.0, 5.0]]
    assert all(got[i] > got[i + 1] for i in range(len(got) - 1))


def test_is_continuous_at_one() -> None:
    x = np.random.default_rng(60).standard_normal(500)
    assert sf.renyi_entropy(x, 1 + 1e-6) == pytest.approx(sf.renyi_entropy(x, 1.0), abs=1e-5)


def test_rejects_a_negative_order() -> None:
    with pytest.raises(ValueError):
        sf.renyi_entropy([0.0, 1.0], -1.0)


@pytest.mark.parametrize("alpha", [4000.0, 1e308])
def test_large_alpha(alpha: float) -> None:
    # ADR 0891: the sum of the shares' powers underflowed to 0 and the call raised
    want = alpha / (alpha - 1) * math.log(4 / 3)
    got = sf.renyi_entropy([0.0, 0.0, 0.0, 1.0], alpha, bins=2)
    assert got == pytest.approx(want, rel=1e-14, abs=0)
