"""Reverse delay (ADR 0298)."""

from __future__ import annotations

import numpy as np
import pytest

import signalforge as sf


def test_each_block_is_the_previous_one_reversed() -> None:
    rng = np.random.default_rng(298)
    x = rng.standard_normal(1000)
    y = sf.reverse_delay(x, 100, 1.0)
    assert np.all(y[:100] == 0.0)
    for q in range(1, 10):
        assert np.array_equal(y[q * 100 : (q + 1) * 100], x[(q - 1) * 100 : q * 100][::-1])


def test_rejects_complex_samples() -> None:
    with pytest.raises(ValueError):
        sf.reverse_delay([1j], 2, 0.5)


@pytest.mark.parametrize("block", [8, 9, 2**63, 2**70])
def test_a_block_past_the_record_leaves_only_the_dry_part(block: int) -> None:
    # q = n // block is 0 for every sample, so the wet signal is 0
    x = np.arange(1.0, 9.0)
    assert sf.reverse_delay(x, block, 0.25).tolist() == (0.75 * x).tolist()
