"""Spectral kurtosis (conventions: Spectral kurtosis; ADR 0918)."""

import numpy as np
import pytest

import signalforge as sf


def test_matches_the_stft() -> None:
    rng = np.random.default_rng(1)
    x = rng.standard_normal(200)
    got = sf.spectral_kurtosis(x, 50.0, nperseg=16, noverlap=8)
    st = sf.stft(x, 50.0, 16, noverlap=8)
    p = np.abs(st.values[:, :9]) ** 2
    want = st.num_segments * np.sum(p**2, axis=0) / np.sum(p, axis=0) ** 2 - 2
    np.testing.assert_allclose(got.values, want, rtol=1e-12, atol=1e-12)
    np.testing.assert_array_equal(got.frequencies, np.arange(9) * 50.0 / 16)
    assert got.num_segments == st.num_segments == 24


def test_gaussian_noise_is_zero() -> None:
    rng = np.random.default_rng(2)
    z = rng.standard_normal(64 * 4000) + 1j * rng.standard_normal(64 * 4000)
    got = sf.spectral_kurtosis(z, 1.0, nperseg=64, noverlap=0, window="rectangular")
    assert got.values.size == 64
    assert np.max(np.abs(got.values)) < 0.15
    np.testing.assert_array_equal(got.frequencies, sf.fft_frequencies(64, 1.0, shifted=True))


def test_real_noise_edges_are_one() -> None:
    # a real Gaussian bin has E|X|^4 = 3 (E|X|^2)^2, so SK is 1 at DC and Nyquist, 0 elsewhere
    x = np.random.default_rng(3).standard_normal(32 * 6000)
    v = sf.spectral_kurtosis(x, 1.0, nperseg=32, noverlap=0, window="rectangular").values
    assert v[0] == pytest.approx(1, abs=0.2)
    assert v[16] == pytest.approx(1, abs=0.2)
    assert np.max(np.abs(v[1:16])) < 0.15


def test_tone_is_minus_one() -> None:
    n = np.arange(4096)
    x = np.cos(2 * np.pi * 8 * n / 64) + 1e-3 * np.random.default_rng(4).standard_normal(4096)
    v = sf.spectral_kurtosis(x, 64.0, nperseg=64, noverlap=0, window="hann").values
    assert v[8] == pytest.approx(-1, abs=1e-3)


def test_impulsive_noise_is_large() -> None:
    rng = np.random.default_rng(5)
    x = 0.1 * rng.standard_normal(64 * 500)
    x[rng.choice(x.size, 20, replace=False)] += 30
    v = sf.spectral_kurtosis(x, 1.0, nperseg=64, noverlap=0).values
    assert np.min(v[1:-1]) > 5


@pytest.mark.parametrize("e", [700, -700, 0])
def test_power_of_two_scale_changes_nothing(e: int) -> None:
    x = np.random.default_rng(6).standard_normal(40)
    base = sf.spectral_kurtosis(x, 1.0, nperseg=8)
    got = sf.spectral_kurtosis(np.ldexp(x, e), 1.0, nperseg=8)
    np.testing.assert_allclose(got.values, base.values, rtol=1e-12, atol=1e-12)


def test_defaults_to_one_segment() -> None:
    got = sf.spectral_kurtosis([1.0, -2.0, 0.5, 3.0], 1.0, window="rectangular")
    assert got.num_segments == 1
    np.testing.assert_allclose(got.values, [-1, -1, -1], rtol=0, atol=1e-12)


def test_zero_power_is_nan() -> None:
    got = sf.spectral_kurtosis([2.0, 2.0, 2.0, 2.0], 1.0, nperseg=2, detrend="constant")
    assert np.all(np.isnan(got.values))


@pytest.mark.parametrize(
    ("samples", "kwargs", "what"),
    [
        ([[1.0, 2.0]], {"nperseg": 1}, "samples"),
        ([1.0, np.nan, 0.0, 1.0], {"nperseg": 2}, "samples"),
        ([1.0, 1j * np.inf], {"nperseg": 2}, "samples"),
        ([1.0, 2.0], {"nperseg": 0}, "nperseg"),
        ([1.0, 2.0], {"nperseg": 3}, "fewer samples"),
        ([1.0, 2.0], {"nperseg": 2, "noverlap": 2}, "noverlap"),
        ([1.0, 2.0, 3.0], {"nperseg": 3, "nfft": 2}, "nfft"),
        ([1.0, 2.0], {"nperseg": 2, "detrend": "cubic"}, "detrend"),
    ],
)
def test_bad_arguments(samples: object, kwargs: dict[str, object], what: str) -> None:
    with pytest.raises(ValueError, match=rf"^{what}"):
        sf.spectral_kurtosis(samples, 1.0, **kwargs)  # type: ignore[arg-type]


def test_bad_rate() -> None:
    with pytest.raises(ValueError, match=r"^sample_rate"):
        sf.spectral_kurtosis([1.0, 2.0], 0.0)
    with pytest.raises(ValueError, match=r"^samples"):
        sf.spectral_kurtosis([1.0, np.nan], 0.0)
