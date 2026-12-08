"""Blackman-Tukey PSD (conventions: Blackman-Tukey PSD; ADR 0681)."""

from __future__ import annotations

import numpy as np
import pytest

import signalforge as sf


@pytest.mark.parametrize("cx", [False, True])
def test_rectangular_full_lag_is_the_periodogram(cx: bool) -> None:
    rng = np.random.default_rng(1)
    for _ in range(50):
        n = int(rng.integers(1, 40))
        x = rng.standard_normal(n) + (1j * rng.standard_normal(n) if cx else 0)
        m = int(rng.integers(2 * n - 1, 100))
        d = sf.blackman_tukey_psd(x, 3.0, n - 1, window="rectangular", nfft=m, one_sided=False)
        want = np.abs(np.fft.fft(x, m)) ** 2 / (n * 3.0)
        np.testing.assert_allclose(d.psd, np.fft.fftshift(want), rtol=1e-9, atol=1e-12 * want.max())


def test_matches_the_direct_sum() -> None:
    rng = np.random.default_rng(2)
    for _ in range(50):
        n = int(rng.integers(2, 30))
        lag = int(rng.integers(0, n))
        x = rng.standard_normal(n) + 1j * rng.standard_normal(n)
        name = str(rng.choice(["hann", "hamming", "blackman", "flattop"]))
        w = sf.window(name, 2 * lag + 1, symmetric=True)
        r = {j: np.sum(x[j:] * np.conj(x[: n - j])) / n for j in range(lag + 1)}
        m = 2 * lag + 1 + int(rng.integers(0, 5))
        want = np.array(
            [
                sum(
                    w[lag + j]
                    * (r[j] if j >= 0 else np.conj(r[-j]))
                    * np.exp(-2j * np.pi * j * k / m)
                    for j in range(-lag, lag + 1)
                ).real
                for k in range(m)
            ]
        )
        d = sf.blackman_tukey_psd(x, 1.0, lag, window=name, nfft=m)
        np.testing.assert_allclose(d.psd, np.fft.fftshift(want), atol=1e-12 * np.abs(want).max())
        assert d.enbw_hz == pytest.approx(w[lag] / np.sum(w))


def test_integrates_to_the_mean_power() -> None:
    # sum of P_k times fs/M is r_0 w_0 when M >= 2L + 1
    rng = np.random.default_rng(3)
    x = rng.standard_normal(64)
    d = sf.blackman_tukey_psd(x, 8.0, 10, nfft=64)
    assert float(np.sum(d.psd)) * d.bin_width == pytest.approx(
        float(np.mean(x * x)), rel=1e-12, abs=0
    )


def test_peaks_at_a_tone() -> None:
    n = np.arange(256)
    x = np.cos(2 * np.pi * 0.2 * n) + 0.1 * np.random.default_rng(4).standard_normal(256)
    d = sf.blackman_tukey_psd(x, 1.0, 40, nfft=1000)
    assert abs(float(d.frequencies[int(np.argmax(d.psd))]) - 0.2) < 0.002


@pytest.mark.parametrize("k", [1, -1, 500, -540])
def test_scales_with_the_square_of_the_samples(k: int) -> None:
    rng = np.random.default_rng(5)
    x = rng.standard_normal(20) + 1j * rng.standard_normal(20)
    a = sf.blackman_tukey_psd(x, 1.0, 6).psd
    b = sf.blackman_tukey_psd(np.ldexp(x.real, k) + 1j * np.ldexp(x.imag, k), 1.0, 6).psd
    np.testing.assert_array_equal(b, np.ldexp(a, 2 * k))


def test_all_zero_samples_give_zeros() -> None:
    d = sf.blackman_tukey_psd(np.zeros(5), 1.0, 2)
    np.testing.assert_array_equal(d.psd, np.zeros(3))


def test_lag_zero_is_flat() -> None:
    d = sf.blackman_tukey_psd([1.0, -2.0, 2.0], 2.0, 0, nfft=4, one_sided=False)
    np.testing.assert_array_equal(d.psd, np.full(4, 3.0 / 2.0))


def test_rejects_bad_arguments() -> None:
    with pytest.raises(ValueError, match="max_lag"):
        sf.blackman_tukey_psd([1.0, 2.0], 1.0, 2)
    with pytest.raises(ValueError, match="nfft"):
        sf.blackman_tukey_psd([1.0, 2.0, 3.0], 1.0, 2, nfft=4)
    with pytest.raises(ValueError, match="unknown window"):
        sf.blackman_tukey_psd([1.0, 2.0, 3.0], 1.0, 1, window="bartlett")
    with pytest.raises(ValueError, match="kaiser"):
        sf.blackman_tukey_psd([1.0, 2.0, 3.0], 1.0, 1, window="kaiser")
    with pytest.raises(ValueError, match="empty"):
        sf.blackman_tukey_psd([], 1.0, 0)
