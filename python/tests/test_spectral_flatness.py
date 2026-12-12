"""Spectral flatness (conventions: Spectra, Spectral flatness; ADR 0120)."""

from __future__ import annotations

import math

import numpy as np
import pytest

import signalforge as sf


@pytest.mark.parametrize(("x", "y", "count"), [(1.0, 10.0, 100), (0.5, 2.0, 37), (3.0, 1e-3, 250)])
def test_two_level_closed_form(x: float, y: float, count: int) -> None:
    n = 1000
    psd = np.full(n, y)
    psd[:count] = x
    a = count / n
    want = x**a * y ** (1 - a) / (a * x + (1 - a) * y)
    r = sf.spectral_flatness(np.arange(n, dtype=np.float64), psd)
    assert r.flatness == pytest.approx(want, rel=1e-12, abs=0)
    assert r.flatness_db == pytest.approx(10 * math.log10(want), abs=1e-10)


def test_a_tone_is_far_from_flat() -> None:
    n = 4096
    x = np.cos(2 * np.pi * 200 * np.arange(n) / n) + 1e-6 * np.random.default_rng(120).normal(
        size=n
    )
    d = sf.welch_psd(x, 1.0, nperseg=n)
    assert sf.spectral_flatness(d.frequencies, d.psd).flatness < 1e-6


def test_white_noise_is_nearly_flat() -> None:
    # a periodogram bin of white noise is exponential, so E ln d = ln E d - Euler's gamma
    rng = np.random.default_rng(1200)
    x = rng.normal(size=1 << 16) + 1j * rng.normal(size=1 << 16)
    d = sf.welch_psd(x, 1.0, nperseg=x.size, window="rectangular")
    assert sf.spectral_flatness(d.frequencies, d.psd).flatness == pytest.approx(
        math.exp(-0.5772156649), rel=1e-2, abs=0
    )


def test_scaling_the_psd_leaves_the_flatness() -> None:
    rng = np.random.default_rng(3)
    f = np.arange(64, dtype=np.float64)
    p = rng.uniform(0.1, 2.0, size=64)
    a = sf.spectral_flatness(f, p, band=(10.3, 40.8))
    b = sf.spectral_flatness(f, 1e6 * p, band=(10.3, 40.8))
    assert b.flatness == pytest.approx(a.flatness, rel=1e-12, abs=0)
    assert b.arithmetic_mean == pytest.approx(1e6 * a.arithmetic_mean, rel=1e-12, abs=0)


def test_flatness_is_at_most_one() -> None:
    rng = np.random.default_rng(4)
    f = np.arange(50, dtype=np.float64)
    for _ in range(20):
        r = sf.spectral_flatness(f, rng.uniform(0, 1, size=50))
        assert 0 <= r.flatness <= 1 + 1e-15


@pytest.mark.parametrize("k", [-900, -500, 500, 900])
def test_flat_psd_far_from_one(k: int) -> None:
    # a flat PSD has G = A = its level and flatness exactly 1; the logs of a level near 2^±900
    # are near ±624, whose rounding exp used to magnify 600 times (ADR 0703)
    level = 1.7 * 2.0**k
    r = sf.spectral_flatness(np.arange(10.0), np.full(10, level))
    assert 1 - 4.5e-16 <= r.flatness <= 1
    assert r.geometric_mean == pytest.approx(level, rel=4.5e-16, abs=0)
    assert -2e-15 <= r.flatness_db <= 0


def test_flat_psd_rounding_above_the_mean() -> None:
    # at this level the mean log rounds just above ln A: flatness is still exactly 1, and G is
    # within an ulp of the level but not above A
    level = float.fromhex("0x1.f35196bbc152ap+23")
    r = sf.spectral_flatness(np.arange(6.0), np.full(6, level))
    assert r.flatness == 1
    assert r.flatness_db == 0
    assert r.geometric_mean <= r.arithmetic_mean
    assert abs(r.geometric_mean - level) <= math.ulp(level)


def test_subnormal_geometric_mean() -> None:
    # G = 3^0.5 2^-1037, subnormal with 37 bits; A = (2^-1074 + 3 2^-1000)/2, so to well below an
    # ulp G/A = 2^-36 / 3^0.5, which G/A computed from the subnormal G would miss by about 1e-11
    r = sf.spectral_flatness(np.arange(2.0), np.array([2.0**-1074, 3 * 2.0**-1000]))
    assert r.flatness == pytest.approx(2.0**-36 / math.sqrt(3), rel=1e-14, abs=0)
    want_db = -360 * math.log10(2) - 5 * math.log10(3)
    assert r.flatness_db == pytest.approx(want_db, rel=1e-14, abs=0)


def test_geometric_mean_far_below_the_mean() -> None:
    # G = 2^-25.5 while A = 2^1022: ln(G/A) is about -726, past exp's range; the mean log's
    # rounding, near 1e-13 for this spread, passes to G
    r = sf.spectral_flatness(np.arange(2.0), np.array([2.0**-1074, 2.0**1023]))
    assert r.geometric_mean == pytest.approx(2.0**-26 * math.sqrt(2), rel=1e-12, abs=0)
    assert r.arithmetic_mean == 2.0**1022
    assert r.flatness_db == pytest.approx(-10475 * math.log10(2), rel=1e-15, abs=0)


@pytest.mark.parametrize(
    ("j", "k"), [(-60, -1000), (-20, -1015), (-200, -900), (-1068, 0), (-10, 1021)]
)
@pytest.mark.parametrize("band", [None, (0.25, 5.75)])
def test_tiny_bins_on_a_tiny_psd_scale_exactly(
    j: int, k: int, band: tuple[float, float] | None
) -> None:
    # ADR 0814: the bin powers psd * delta and the products width * density are subnormal or 0
    f, p = np.arange(7.0), np.array([0.3, 1.7, 2.9, 0.1, 5.3, 0.4, 1.1])
    a = sf.spectral_flatness(f, p, band=band)
    b = sf.spectral_flatness(
        np.ldexp(f, j), np.ldexp(p, k), band=None if band is None else np.ldexp(band, j)
    )
    assert b == sf.SpectralFlatness(
        math.ldexp(a.geometric_mean, k), math.ldexp(a.arithmetic_mean, k), a.flatness, a.flatness_db
    )
