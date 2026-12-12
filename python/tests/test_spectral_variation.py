"""Spectral variation (conventions: Spectra, Spectral variation; ADR 0131)."""

from __future__ import annotations

import numpy as np
import pytest

import signalforge as sf

F = np.arange(10.0)
A = np.array([0.0, 1.0, 3.0, 2.0, 5.0, 0.5, 0.0, 4.0, 1.0, 0.2])
B = np.array([1.0, 0.5, 2.0, 4.0, 1.0, 0.0, 2.0, 3.0, 0.1, 0.7])


def test_swapping_the_frames_changes_nothing() -> None:
    want = sf.spectral_variation(F, A, B)
    assert sf.spectral_variation(F, B, A) == pytest.approx(want, rel=1e-13, abs=0)


def test_scaling_a_frame_changes_nothing() -> None:
    want = sf.spectral_variation(F, A, B, band=(1.25, 8.0))
    got = sf.spectral_variation(F, 3e5 * A, 0.01 * B, band=(1.25, 8.0))
    assert got == pytest.approx(want, rel=1e-12, abs=0)


def test_random_frames_stay_in_range() -> None:
    rng = np.random.default_rng(5)
    for _ in range(50):
        v = sf.spectral_variation(F, rng.exponential(size=10), rng.exponential(size=10))
        assert 0.0 <= v <= 1.0


@pytest.mark.parametrize(("s0", "s1"), [(1015, 1015), (-1000, -1000), (1015, -1000)])
def test_frames_past_the_squares_vary_as_at_unit_scale(s0: int, s1: int) -> None:
    # each frame divided by a power of 2 of its own, exactly, so the squares stay finite and
    # nonzero: the same value to the bit (ADR 0690)
    want = sf.spectral_variation(F, A, B)
    assert sf.spectral_variation(F, np.ldexp(A, s0), np.ldexp(B, s1)) == want


@pytest.mark.parametrize("k", [-1000, -600, 600, 1000])
def test_axis_scale_changes_nothing(k: int) -> None:
    # the widths divided by a power of 2 of the widest, exactly, so the product of the squared
    # norms stays finite and nonzero: the same value to the bit (ADR 0805)
    want = sf.spectral_variation(F, A, B)
    assert sf.spectral_variation(np.ldexp(F, k), A, B) == want


@pytest.mark.parametrize(
    ("j", "k"), [(-60, -1000), (-20, -1015), (-200, -900), (-1068, 0), (-10, 1021)]
)
@pytest.mark.parametrize("band", [None, (0.25, 8.75)])
def test_tiny_bins_on_a_tiny_psd_scale_exactly(
    j: int, k: int, band: tuple[float, float] | None
) -> None:
    # ADR 0816: the bin powers psd * delta are subnormal or 0, but the densities are not
    a = sf.spectral_variation(F, A, B, band=band)
    assert (
        sf.spectral_variation(
            np.ldexp(F, j),
            np.ldexp(A, k),
            np.ldexp(B, k),
            band=None if band is None else np.ldexp(band, j),
        )
        == a
    )
