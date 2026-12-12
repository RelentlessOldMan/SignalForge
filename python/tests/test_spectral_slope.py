"""Spectral slope (conventions: Spectra, Spectral slope; ADR 0127)."""

from __future__ import annotations

import math

import numpy as np
import pytest

import signalforge as sf

P = np.array([0.0, 1.0, 3.0, 2.0, 5.0, 0.5, 0.0, 4.0, 1.0, 0.2])
F = np.arange(10.0)


@pytest.mark.parametrize("m", [2, 3, 7, 64, 501])
def test_a_sampled_line_gives_the_staircase_slope(m: int) -> None:
    f = np.arange(float(m))
    got = sf.spectral_slope(f, 5.0 + 0.3 * f)
    assert got.slope == pytest.approx(0.3 * (1 - 1 / m**2), rel=1e-11, abs=0)
    assert got.level == pytest.approx(5.0 + 0.3 * (m - 1) / 2, rel=1e-12, abs=0)


def test_level_times_width_is_the_band_power() -> None:
    band = (1.2, 7.9)
    got = sf.spectral_slope(F, P, band=band)
    power = sf.spectral_moments(F, P, band=band).power
    assert got.level * (band[1] - band[0]) == pytest.approx(power, rel=1e-12, abs=0)
    assert got.center == pytest.approx(4.55)


def test_mirroring_negates_the_slope() -> None:
    got, mirrored = sf.spectral_slope(F, P), sf.spectral_slope(F, P[::-1])
    assert mirrored.slope == pytest.approx(-got.slope, rel=1e-12, abs=0)
    assert mirrored.level == pytest.approx(got.level, rel=1e-12, abs=0)


def test_shifting_the_axis_changes_only_the_center() -> None:
    want = sf.spectral_slope(F, P)
    got = sf.spectral_slope(F + 1e4, P)
    assert got.center == pytest.approx(want.center + 1e4)
    assert got.level == pytest.approx(want.level, rel=1e-12, abs=0)
    assert got.slope == pytest.approx(want.slope, rel=1e-8, abs=0)


def test_db_of_an_exponential_psd() -> None:
    # 10 log10 of 10^(-0.05 f) is -0.5 f dB: a dB line, flattened by the staircase.
    m = 40
    f = np.arange(float(m))
    got = sf.spectral_slope(f, 10 ** (-0.05 * f), db=True)
    assert got.slope == pytest.approx(-0.5 * (1 - 1 / m**2), rel=1e-11, abs=0)


@pytest.mark.parametrize(
    ("k", "j"), [(-1000, 0), (-400, 0), (400, 0), (1000, 0), (0, -1000), (0, 1000), (600, -900)]
)
def test_powers_of_two_scale_the_fit_exactly(k: int, j: int) -> None:
    # the axis over 2^k and the PSD over 2^e before the sums, exactly, so no width cubed or
    # product leaves the doubles: the unit-scale fit scaled to the bit (ADR 0806)
    want = sf.spectral_slope(F, P)
    got = sf.spectral_slope(np.ldexp(F, k), np.ldexp(P, j))
    assert got.center == np.ldexp(want.center, k)
    assert got.level == np.ldexp(want.level, j)
    assert got.slope == np.ldexp(want.slope, j - k)


def test_a_band_inside_one_tiny_bin_has_power() -> None:
    # density 2^-1000 over 2^-80 Hz: the band power underflows to 0, but the density is positive,
    # and the flat fit is that density (ADR 0806)
    f = np.ldexp(np.arange(4.0), -50)
    band = (math.ldexp(1.0, -50), math.ldexp(1.0, -50) + math.ldexp(1.0, -80))
    got = sf.spectral_slope(f, np.full(4, math.ldexp(1.0, -1000)), band=band)
    assert got.level == math.ldexp(1.0, -1000)
    assert got.slope == 0.0


@pytest.mark.parametrize(
    ("j", "k"), [(-60, -1000), (-20, -1015), (-200, -900), (-1068, 0), (-10, 1021)]
)
@pytest.mark.parametrize("band", [None, (0.25, 8.75)])
def test_tiny_bins_on_a_tiny_psd_scale_exactly(
    j: int, k: int, band: tuple[float, float] | None
) -> None:
    # ADR 0816: the bin powers psd * delta are subnormal or 0, but the densities are not
    a = sf.spectral_slope(F, P, band=band)
    b = sf.spectral_slope(
        np.ldexp(F, j), np.ldexp(P, k), band=None if band is None else np.ldexp(band, j)
    )
    with np.errstate(over="ignore"):  # a slope past the doubles is inf
        slope = float(np.ldexp(a.slope, k - j))
    want = (math.ldexp(a.center, j), math.ldexp(a.level, k), slope)
    assert (b.center, b.level, b.slope) == want
