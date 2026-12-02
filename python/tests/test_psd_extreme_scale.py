"""Welch and multitaper PSDs of samples past 2^+-200 (ADR 0683)."""

from __future__ import annotations

import warnings
from collections.abc import Callable

import numpy as np
import pytest
from numpy.typing import NDArray

import signalforge as sf

PSDS: dict[str, Callable[[NDArray[np.complex128], float], NDArray[np.float64]]] = {
    "welch_mean": lambda x, fs: sf.welch_psd(x, fs, nperseg=16).psd,
    "welch_median": lambda x, fs: sf.welch_psd(x, fs, nperseg=16, average="median").psd,
    "welch_linear": lambda x, fs: sf.welch_psd(x, fs, nperseg=16, detrend="linear").psd,
    "multitaper": lambda x, fs: sf.multitaper_psd(x, fs, 2.5).psd,
}


@pytest.mark.parametrize("name", list(PSDS))
@pytest.mark.parametrize(("k", "j"), [(-600, -1000), (-560, -1000), (560, 1000), (600, 1000)])
def test_scaled_samples_and_rate_scale_the_density_exactly(name: str, k: int, j: int) -> None:
    # the samples times 2^k and the rate times 2^j: the density times 2^(2k - j), all normal
    rng = np.random.default_rng(12)
    x = rng.standard_normal(48) + 1j * rng.standard_normal(48)
    base = PSDS[name](x, 1.0)
    y = np.ldexp(x.real, k) + 1j * np.ldexp(x.imag, k)
    np.testing.assert_array_equal(PSDS[name](y, 2.0**j), np.ldexp(base, 2 * k - j))


def test_real_samples_too() -> None:
    x = np.random.default_rng(13).standard_normal(40)
    base = sf.welch_psd(x, 1.0, nperseg=16).psd
    got = sf.welch_psd(np.ldexp(x, 700), 2.0**1000, nperseg=16).psd
    np.testing.assert_array_equal(got, np.ldexp(base, 400))


def test_spectrogram_and_adaptive_multitaper_too() -> None:
    x = np.random.default_rng(14).standard_normal(40)
    base = sf.spectrogram(x, 1.0, 16).psd
    got = sf.spectrogram(np.ldexp(x, -600), 2.0**-1000, 16).psd
    np.testing.assert_array_equal(got, np.ldexp(base, -200))
    base = sf.multitaper_psd(x, 1.0, 2.5, adaptive=True).psd
    got = sf.multitaper_psd(np.ldexp(x, 600), 2.0**1000, 2.5, adaptive=True).psd
    np.testing.assert_array_equal(got, np.ldexp(base, 200))


@pytest.mark.parametrize("name", [*PSDS, "multitaper_adaptive", "spectrogram"])
def test_a_density_past_the_doubles_is_inf_without_a_warning(name: str) -> None:
    # samples at 2^150 are below the 2^200 threshold, so only fs = 2^-1000 leaves the doubles
    psds = PSDS | {
        "multitaper_adaptive": lambda x, fs: sf.multitaper_psd(x, fs, 2.5, adaptive=True).psd,
        "spectrogram": lambda x, fs: sf.spectrogram(x, fs, 16).psd.ravel(),
    }
    rng = np.random.default_rng(15)
    x = np.ldexp(rng.standard_normal(48), 150) + 1j * np.ldexp(rng.standard_normal(48), 150)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        got = psds[name](x, 2.0**-1000)
    assert np.all(got == np.inf)
