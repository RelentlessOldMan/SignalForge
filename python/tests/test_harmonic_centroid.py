"""Harmonic centroid and spread (conventions: Spectra, Harmonic centroid; ADR 0145)."""

from __future__ import annotations

import math

import numpy as np
import pytest

import signalforge as sf

TONES = np.array([101.0, 199.0, 302.0, 405.0, 150.0])
HEIGHTS = np.array([5.0, 3.0, 2.0, 1.0, 7.0])
ORDERS = np.array([1, 2, 3, 4, 0])


def test_scaling_heights_leaves_it_unchanged() -> None:
    a = sf.harmonic_centroid(TONES, HEIGHTS, ORDERS)
    b = sf.harmonic_centroid(TONES, 6.0 * HEIGHTS, ORDERS)
    assert (b.centroid, b.spread) == pytest.approx((a.centroid, a.spread), rel=1e-12, abs=0)


def test_scaling_frequencies_scales_both() -> None:
    a = sf.harmonic_centroid(TONES, HEIGHTS, ORDERS)
    b = sf.harmonic_centroid(2.5 * TONES, HEIGHTS, ORDERS)
    assert (b.centroid, b.spread) == pytest.approx(
        (2.5 * a.centroid, 2.5 * a.spread), rel=1e-12, abs=0
    )


@pytest.mark.parametrize(("j", "i"), [(900, 0), (-1000, 0), (-1040, -535), (0, -535), (0, 509)])
def test_scaled_frequencies_and_heights(j: int, i: int) -> None:
    # ADR 0823: frequencies times 2^j scale both by 2^j, heights times 2^(2i) change nothing;
    # near the largest double the sums passed it, below 2^-511 the squares lost digits, and
    # subnormal heights on tiny frequencies gave 0
    t, h, m = [100.0, 300.0, 250.0], [9.0, 4.0, 1.0], [1, 2, 0]
    want = sf.harmonic_centroid(t, h, m)
    got = sf.harmonic_centroid(np.ldexp(t, j), np.ldexp(h, 2 * i), m)
    assert got.centroid == math.ldexp(want.centroid, j)
    assert got.spread == math.ldexp(want.spread, j)
