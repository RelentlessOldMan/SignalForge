"""Hampel filter (ADR 0235)."""

from __future__ import annotations

import numpy as np

import signalforge as sf


def test_removes_spikes_and_keeps_the_rest() -> None:
    rng = np.random.default_rng(12)
    x = rng.standard_normal(500)
    spikes = [50, 170, 333, 410]
    dirty = x.copy()
    dirty[spikes] += 40.0
    y = sf.hampel_filter(dirty, 11)
    assert np.all(np.abs(y[spikes]) < 5)
    kept = y == dirty
    assert kept.mean() > 0.95


def test_zero_threshold_is_the_median_filter_where_it_differs() -> None:
    x = np.array([3.0, -1.0, 4.0, 1.0, -5.0, 9.0, 2.0])
    assert np.array_equal(sf.hampel_filter(x, 3, 0.0), sf.median_filter(x, 3))


def test_kappa_is_the_nearest_double_to_one_over_the_quartile() -> None:
    # 1/Phi^-1(3/4) = 1.48260221850560186...; the double 1.482602218505602 lies above it, so a
    # deviation of exactly that much, with MAD 1 and threshold 1, is past the limit, and the
    # double just below 1.4826022185056018 is not
    above, below = 1.482602218505602, 1.4826022185056018
    assert sf.hampel_filter([-1.0, above, 0.0], 3, 1.0)[1] == 0.0
    assert sf.hampel_filter([-1.0, below, 0.0], 3, 1.0)[1] == below
