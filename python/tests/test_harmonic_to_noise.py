"""Harmonic-to-noise ratio (conventions: Spectra, Harmonic-to-noise ratio; ADR 0143)."""

from __future__ import annotations

import math

import numpy as np
import pytest

import signalforge as sf

FREQS = np.arange(64) * 5.0
PSD = 1.0 + np.cos(FREQS / 7.0) ** 2


def test_scaling_psd_leaves_ratio_unchanged() -> None:
    a = sf.harmonic_to_noise(FREQS, PSD, 40.0, 5.0)
    b = sf.harmonic_to_noise(FREQS, 9.0 * PSD, 40.0, 5.0)
    assert b.ratio == pytest.approx(a.ratio, rel=1e-12, abs=0)
    assert b.harmonic == pytest.approx(9.0 * a.harmonic, rel=1e-12, abs=0)


def test_sine_in_white_noise() -> None:
    # A unit sine on a bin has power 1/2; white noise of variance 0.01 spreads 0.01 over the
    # one-sided spectrum, so the ratio is about 50 (17 dB). The noise sum over ~2048 bins has a
    # relative spread of about 2 %.
    n, fs, f0, sigma = 4096, 4096.0, 1000.0, 0.1
    rng = np.random.default_rng(143)
    t = np.arange(n) / fs
    x = np.sin(2 * np.pi * f0 * t) + sigma * rng.standard_normal(n)
    psd = 2 * np.abs(np.fft.rfft(x)) ** 2 / n**2
    got = sf.harmonic_to_noise(np.fft.rfftfreq(n, 1 / fs), psd, f0, 0.0)
    assert got.ratio == pytest.approx(0.5 / sigma**2, rel=0.1, abs=0)


@pytest.mark.parametrize("k", [100, 500, 700, 1000])
def test_ratios_past_the_doubles_keep_their_db(k: int) -> None:
    # the harmonics times 2^k and the rest times 2^-k add 2k 10 log10(2) dB, whether or not the
    # ratio is a double (ADR 0809)
    near = (FREQS > 0) & (FREQS % 35 == 0)
    base = sf.harmonic_to_noise(FREQS, PSD, 35.0, 0.0).ratio_db
    p = np.where(near, PSD * 2.0**k, PSD * 2.0**-k)
    got = sf.harmonic_to_noise(FREQS, p, 35.0, 0.0).ratio_db
    assert got == pytest.approx(base + 20 * k * np.log10(2), rel=1e-14, abs=0)
    p = np.where(near, PSD * 2.0**-k, PSD * 2.0**k)
    got = sf.harmonic_to_noise(FREQS, p, 35.0, 0.0).ratio_db
    assert got == pytest.approx(base - 20 * k * np.log10(2), rel=1e-14, abs=0)


@pytest.mark.parametrize(
    ("j", "k"), [(-60, -1000), (-20, -1015), (-200, -900), (-1068, 0), (-10, 1021)]
)
def test_tiny_bins_on_a_tiny_psd_scale_exactly(j: int, k: int) -> None:
    # ADR 0815: the bin powers psd * delta are subnormal or 0
    a = sf.harmonic_to_noise(FREQS, PSD, 40.0, 5.0)
    b = sf.harmonic_to_noise(
        np.ldexp(FREQS, j), np.ldexp(PSD, k), math.ldexp(40.0, j), math.ldexp(5.0, j)
    )
    harmonic, noise = math.ldexp(a.harmonic, j + k), math.ldexp(a.noise, j + k)
    assert b == sf.HarmonicToNoise(harmonic, noise, a.ratio, a.ratio_db)


def test_the_smallest_fundamental_takes_half_width_zero() -> None:
    # ADR 0824: f0/2 rounded to 0, and f/f0 passed the doubles; 2^-1074 divides every bin
    got = sf.harmonic_to_noise([0.0, 1.0, 2.0, 3.0], [1.0, 1.0, 1.0, 1.0], 2.0**-1074, 0.0)
    assert (got.harmonic, got.noise) == (3.0, 1.0)


def test_a_harmonic_past_the_largest_double_is_found() -> None:
    # ADR 0824: 2 f0 = 2^1024 passed the doubles, so the bin 2^1021 below it was noise
    b = 2.0**1021
    got = sf.harmonic_to_noise(
        [0.0, b, 2 * b, 3 * b, 4 * b, 5 * b, 6 * b, 7 * b], [2.0**-30] * 8, 2.0**1023, 1.5 * b
    )
    assert (got.harmonic, got.noise) == (b / 2**28, b / 2**28)
