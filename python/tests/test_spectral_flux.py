"""Spectral flux (conventions: Spectra, Spectral flux; ADR 0129)."""

from __future__ import annotations

import math

import numpy as np
import pytest

import signalforge as sf

F = np.arange(10.0)
A = np.array([0.0, 1.0, 3.0, 2.0, 5.0, 0.5, 0.0, 4.0, 1.0, 0.2])
B = np.array([1.0, 0.5, 2.0, 4.0, 1.0, 0.0, 2.0, 3.0, 0.1, 0.7])


def test_unrectified_is_symmetric() -> None:
    there = sf.spectral_flux(F, A, B, rectify=False)
    back = sf.spectral_flux(F, B, A, rectify=False)
    assert there == pytest.approx(back, rel=1e-13, abs=0)


def test_rises_and_falls_add_in_squares() -> None:
    up = sf.spectral_flux(F, A, B)
    down = sf.spectral_flux(F, B, A)
    both = sf.spectral_flux(F, A, B, rectify=False)
    assert up**2 + down**2 == pytest.approx(both**2, rel=1e-12, abs=0)


def test_scaling_a_frame_changes_nothing_normalized() -> None:
    want = sf.spectral_flux(F, A, B, band=(1.25, 8.0))
    got = sf.spectral_flux(F, 3e5 * A, 0.01 * B, band=(1.25, 8.0))
    assert got == pytest.approx(want, rel=1e-12, abs=0)


def test_lengths_must_match() -> None:
    with pytest.raises(ValueError):
        sf.spectral_flux(F, A, B[:-1])


@pytest.mark.parametrize(
    ("k", "j"),
    [(-1000, 0), (-600, 0), (600, 0), (1000, 0), (0, -1000), (0, 1000), (600, -900), (-10, 1021)],
)
@pytest.mark.parametrize("normalize", [False, True])
@pytest.mark.parametrize("rectify", [False, True])
def test_powers_of_two_scale_the_flux_exactly(
    k: int, j: int, normalize: bool, rectify: bool
) -> None:
    # widths, densities and rises over powers of 2 before any square, exactly: the axis times
    # 2^k and the frames times 2^j scale the unit-scale flux by 2^(j + k/2), or by 2^(-k/2)
    # normalized, to the bit (ADR 0807)
    want = sf.spectral_flux(F, A, B, normalize=normalize, rectify=rectify)
    got = sf.spectral_flux(
        np.ldexp(F, k), np.ldexp(A, j), np.ldexp(B, j), normalize=normalize, rectify=rectify
    )
    assert got == np.ldexp(want, -k // 2 if normalize else j + k // 2)


@pytest.mark.parametrize("normalize", [False, True])
def test_subnormal_widths_scale_the_flux_exactly(normalize: bool) -> None:
    # bins 2^-1060 Hz wide, with frames whose bin powers are still exact: a rise squared times
    # such a width loses bits, a scaled one does not (ADR 0807)
    p0 = np.array([1.0, 2.0, 1.5, 1.0])
    p1 = np.array([2.0 + 2.0**-10, 1.0, 1.75, 3.0])
    f = np.arange(4.0)
    want = sf.spectral_flux(f, p0, p1, normalize=normalize, rectify=False)
    got = sf.spectral_flux(np.ldexp(f, -1060), p0, p1, normalize=normalize, rectify=False)
    assert got == np.ldexp(want, 530 if normalize else -530)


@pytest.mark.parametrize(
    ("j", "k"), [(-60, -1000), (-20, -1015), (-200, -900), (-1068, 0), (-10, 1021)]
)
@pytest.mark.parametrize("band", [None, (0.25, 8.75)])
def test_tiny_bins_on_a_tiny_psd_scale_exactly(
    j: int, k: int, band: tuple[float, float] | None
) -> None:
    # ADR 0816: the bin powers psd * delta are subnormal or 0, but the densities are not; j is
    # even, so the flux scales by a power of 2
    for normalize in (True, False):
        a = sf.spectral_flux(F, A, B, band=band, normalize=normalize)
        b = sf.spectral_flux(
            np.ldexp(F, j),
            np.ldexp(A, k),
            np.ldexp(B, k),
            band=None if band is None else np.ldexp(band, j),
            normalize=normalize,
        )
        assert b == math.ldexp(a, -j // 2 if normalize else k + j // 2)


def test_a_bad_frame_is_named_before_a_bad_band() -> None:
    # both frames are checked before the band, as in C#
    bad = B.copy()
    bad[3] = -1.0
    with pytest.raises(ValueError, match="psd must be"):
        sf.spectral_flux(F, A, bad, band=(5.0, 1.0))
