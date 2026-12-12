"""Spectral entropy (conventions: Spectra, Spectral entropy; ADR 0128)."""

from __future__ import annotations

import math

import numpy as np
import pytest

import signalforge as sf

P = np.array([0.0, 1.0, 3.0, 2.0, 5.0, 0.5, 0.0, 4.0, 1.0, 0.2])
F = np.arange(10.0)


def test_scaling_the_psd_changes_nothing() -> None:
    want = sf.spectral_entropy(F, P)
    got = sf.spectral_entropy(F, 1e7 * P)
    assert got.entropy == pytest.approx(want.entropy, rel=1e-12, abs=0)
    assert got.normalized == pytest.approx(want.normalized, rel=1e-12, abs=0)


def test_stretching_the_axis_scales_the_bandwidth() -> None:
    want = sf.spectral_entropy(F, P)
    got = sf.spectral_entropy(250.0 * F, P)
    assert got.entropy_bandwidth == pytest.approx(250.0 * want.entropy_bandwidth, rel=1e-11, abs=0)
    assert got.normalized == pytest.approx(want.normalized, rel=1e-11, abs=0)


def test_tone_over_a_low_floor_is_narrow() -> None:
    p = np.full(1000, 1e-6)
    p[400] = 1.0
    got = sf.spectral_entropy(np.arange(1000.0), p)
    assert got.normalized < 0.005


def test_white_noise_periodogram() -> None:
    n = 200_000
    p = np.random.default_rng(11).exponential(size=n)
    got = sf.spectral_entropy(np.arange(float(n)), p)
    assert got.normalized == pytest.approx(math.exp(np.euler_gamma - 1), rel=0.01, abs=0)


@pytest.mark.parametrize(("k", "j"), [(-1060, 1000), (-1000, 0), (1000, -1000), (1020, -1020)])
def test_powers_of_two_on_the_axis_add_k_ln2(k: int, j: int) -> None:
    # the axis times 2^k adds k ln 2 to the entropy and scales the bandwidth by 2^k; the PSD
    # times 2^j changes nothing (ADR 0810)
    g = F - 4.5
    want = sf.spectral_entropy(g, P)
    got = sf.spectral_entropy(np.ldexp(g, k), np.ldexp(P, j))
    assert got.entropy == pytest.approx(want.entropy + k * math.log(2), rel=1e-14, abs=0)
    assert got.entropy_bandwidth == pytest.approx(
        math.ldexp(want.entropy_bandwidth, k), rel=1e-13, abs=0
    )
    assert got.normalized == pytest.approx(want.normalized, rel=1e-13, abs=0)


def test_flat_normalized_is_at_most_one() -> None:
    # e^h rounds up on 0.1 Hz bins; the exact value is 1 (ADR 0810)
    assert sf.spectral_entropy(np.arange(10) * 0.1, np.ones(10)).normalized == 1.0


@pytest.mark.parametrize(
    ("j", "k"), [(-60, -1000), (-20, -1015), (-200, -900), (-1068, 0), (-10, 1021)]
)
@pytest.mark.parametrize("band", [None, (0.25, 8.75)])
def test_tiny_bins_on_a_tiny_psd_scale_exactly(
    j: int, k: int, band: tuple[float, float] | None
) -> None:
    # ADR 0815: the bin powers psd * delta are subnormal or 0, but the densities are not
    a = sf.spectral_entropy(F, P, band=band)
    b = sf.spectral_entropy(
        np.ldexp(F, j), np.ldexp(P, k), band=None if band is None else np.ldexp(band, j)
    )
    assert (b.entropy_bandwidth, b.normalized) == (math.ldexp(a.entropy_bandwidth, j), a.normalized)
    assert b.entropy == pytest.approx(a.entropy + j * math.log(2), rel=1e-15, abs=1e-12)
