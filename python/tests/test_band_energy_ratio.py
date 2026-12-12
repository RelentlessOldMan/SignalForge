"""Band energy ratio (conventions: Spectra, Band energy ratio; ADR 0134)."""

from __future__ import annotations

import math

import numpy as np
import pytest

import signalforge as sf

F = np.arange(10.0)
P = np.array([3.0, 1.0, 3.0, 2.0, 5.0, 0.5, 0.1, 4.0, 1.0, 0.2])


def test_low_and_high_add_to_the_channel_power() -> None:
    got = sf.band_energy_ratio(F, P, 3.7, band=(0.25, 8.6))
    assert got.low + got.high == pytest.approx(sf.channel_power(F, P, 0.25, 8.6), rel=1e-12, abs=0)


def test_mirroring_inverts_the_ratio() -> None:
    there = sf.band_energy_ratio(F, P, 4.5)
    back = sf.band_energy_ratio(F, P[::-1], 4.5)
    assert back.ratio == pytest.approx(1 / there.ratio, rel=1e-12, abs=0)
    assert back.ratio_db == pytest.approx(-there.ratio_db, rel=1e-12, abs=0)


def test_no_low_power_is_infinite() -> None:
    got = sf.band_energy_ratio(F, np.where(F < 5, 0.0, P), 4.5)
    assert got.low == 0
    assert got.ratio == math.inf
    assert got.ratio_db == math.inf


def test_no_high_power_is_zero() -> None:
    got = sf.band_energy_ratio(F, np.where(F < 5, P, 0.0), 4.5)
    assert got.ratio == 0
    assert got.ratio_db == -math.inf


@pytest.mark.parametrize("k", [100, 500, 700, 1000])
def test_ratios_past_the_doubles_keep_their_db(k: int) -> None:
    # 2^-k below the split and 2^k above: ratio 2^2k, whose dB is finite though the ratio need
    # not be (ADR 0809)
    p = np.where(F < 5, 2.0**-k, 2.0**k)
    want = 20 * k * math.log10(2)
    assert sf.band_energy_ratio(F, p, 4.5).ratio_db == pytest.approx(want, rel=1e-14, abs=0)
    assert sf.band_energy_ratio(F, 1 / p, 4.5).ratio_db == pytest.approx(-want, rel=1e-14, abs=0)


@pytest.mark.parametrize(
    ("j", "k"), [(-60, -1000), (-20, -1015), (-200, -900), (-1068, 0), (-10, 1021)]
)
@pytest.mark.parametrize("band", [None, (0.25, 8.75)])
def test_tiny_bins_on_a_tiny_psd_scale_exactly(
    j: int, k: int, band: tuple[float, float] | None
) -> None:
    # ADR 0815: the bin powers psd * delta and the products width * density are subnormal or 0
    a = sf.band_energy_ratio(F, P, 3.5, band=band)
    b = sf.band_energy_ratio(
        np.ldexp(F, j),
        np.ldexp(P, k),
        math.ldexp(3.5, j),
        band=None if band is None else np.ldexp(band, j),
    )
    low, high = math.ldexp(a.low, j + k), math.ldexp(a.high, j + k)
    assert b == sf.BandEnergyRatio(low, high, a.ratio, a.ratio_db)
