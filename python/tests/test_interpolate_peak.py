"""Peak interpolation (conventions: Spectra, Peak interpolation; ADR 0136)."""

from __future__ import annotations

import numpy as np
import pytest

import signalforge as sf

K = np.arange(16.0)


@pytest.mark.parametrize("mu", [6.5, 6.75, 7.0, 7.1, 7.49])
def test_db_fit_recovers_a_gaussian(mu: float) -> None:
    psd = 3.0 * np.exp(-((K - mu) ** 2) / 8)
    got = sf.interpolate_peak(K, psd, round(mu))
    assert got.frequency == pytest.approx(mu, abs=1e-12)
    assert got.height == pytest.approx(3.0, rel=1e-12, abs=0)


@pytest.mark.parametrize("scale", ["db", "linear"])
def test_scaling_scales_the_height(scale: str) -> None:
    psd = np.array([0.4, 1.0, 2.5, 3.0, 1.2, 0.3])
    base = sf.interpolate_peak(K[:6], psd, 3, scale=scale)
    scaled = sf.interpolate_peak(K[:6], 7 * psd, 3, scale=scale)
    assert scaled.offset == pytest.approx(base.offset, abs=1e-12)
    assert scaled.height == pytest.approx(7 * base.height, rel=1e-12, abs=0)


def test_hann_tone_between_bins() -> None:
    n, fs, f0 = 1024, 1024.0, 100.3
    t = np.arange(n) / fs
    x = np.cos(2 * np.pi * f0 * t) * np.hanning(n)
    psd = np.abs(np.fft.rfft(x)) ** 2
    f = np.fft.rfftfreq(n, 1 / fs)
    got = sf.interpolate_peak(f, psd, int(np.argmax(psd)))
    assert abs(got.frequency - f0) < 0.05


def test_index_must_be_an_integer() -> None:
    with pytest.raises(ValueError):
        sf.interpolate_peak(K[:4], [1.0, 2.0, 3.0, 2.0], 2.0)  # type: ignore[arg-type]


NARROW = np.array([0.0, 2.0**-10, 2.0**-9])


@pytest.mark.parametrize("j", [-1060, -1000, 1000, 1022])
def test_linear_powers_of_two_scale_the_height_exactly(j: int) -> None:
    # the three over the peak's power of 2 first, so 2b stays a double: offset unchanged and
    # height times 2^j, to the bit (ADR 0811)
    x = np.array([1.5, 2.0, 1.0])
    want = sf.interpolate_peak(NARROW, x, 1, scale="linear")
    got = sf.interpolate_peak(NARROW, np.ldexp(x, j), 1, scale="linear")
    assert (got.frequency, got.offset) == (want.frequency, want.offset)
    assert got.height == np.ldexp(want.height, j)


@pytest.mark.parametrize("j", [-1000, 1000, 1022])
def test_db_powers_of_two_scale_the_height(j: int) -> None:
    # the dB height from the peak bin's own value: inf only past the doubles (ADR 0811)
    x = np.array([1.5, 2.0, 1.0])
    want = sf.interpolate_peak(NARROW, x, 1)
    got = sf.interpolate_peak(NARROW, np.ldexp(x, j), 1)
    assert got.offset == pytest.approx(want.offset, rel=1e-12, abs=0)
    assert got.height == pytest.approx(np.ldexp(want.height, j), rel=1e-12, abs=0)


def test_db_height_of_equal_neighbours_is_the_peak() -> None:
    top = np.finfo(float).max
    assert sf.interpolate_peak(NARROW, [top / 2, top, top / 2], 1).height == top


def test_bins_are_checked_before_the_index() -> None:
    # as in C#
    with pytest.raises(ValueError, match="psd must be"):
        sf.interpolate_peak([0.0, 1.0, 2.0], [1.0, -1.0, 1.0], -1)
