"""Capon spectrum (conventions: Capon spectrum; ADR 0678)."""

import numpy as np
import pytest

from signalforge import capon_spectrum, correlation_eigenvalues


def _mean_correlation(x: np.ndarray, m: int) -> np.ndarray:
    snaps = np.lib.stride_tricks.sliding_window_view(x.astype(np.complex128), m)
    return np.asarray(snaps.T @ snaps.conj() / snaps.shape[0])


@pytest.mark.parametrize("fb", [False, True])
def test_peaks_at_a_tone_with_its_power(fb: bool) -> None:
    rng = np.random.default_rng(1)
    n, a = 4000, 1.5
    x = a * np.exp(2j * np.pi * 0.2 * np.arange(n)) + 0.1 * (
        rng.standard_normal(n) + 1j * rng.standard_normal(n)
    )
    fr = np.linspace(-0.5, 0.5, 201)
    c = capon_spectrum(x, 1.0, fr, 8, forward_backward=fb)
    assert fr[np.argmax(c)] == pytest.approx(0.2)
    # |A|^2 + sigma^2/m, sigma^2 = 0.02
    assert c[np.argmax(c)] == pytest.approx(a * a + 0.02 / 8, rel=0.01, abs=0)


def test_even_for_real_samples() -> None:
    x = np.cos(0.7 * np.arange(30)) + 0.1 * np.random.default_rng(2).standard_normal(30)
    fr = np.array([0.05, 0.11, 0.3, 0.42])
    np.testing.assert_allclose(capon_spectrum(x, 1.0, fr, 5), capon_spectrum(x, 1.0, -fr, 5))


@pytest.mark.parametrize("k", [1, -1, 400, -400])
def test_scales_with_the_square_of_the_samples(k: int) -> None:
    x = np.random.default_rng(3).standard_normal(20) + 0.5j
    fr = [0.0, 0.2, -0.35]
    a = capon_spectrum(x, 1.0, fr, 6)
    np.testing.assert_array_equal(
        capon_spectrum(np.ldexp(x.real, k) + 1j * np.ldexp(x.imag, k), 1.0, fr, 6),
        np.ldexp(a, 2 * k),
    )


def test_between_the_bounds() -> None:
    # lambda_min(R)/m <= 1/(e^H R^-1 e) <= e^H R e / m^2 (Cauchy-Schwarz), for every f
    rng = np.random.default_rng(4)
    fr = np.linspace(-0.5, 0.5, 37)
    for _ in range(200):
        m = int(rng.integers(2, 8))
        n = int(rng.integers(2 * m - 1, 40))
        x = rng.standard_normal(n) + 1j * rng.standard_normal(n) * float(rng.integers(0, 2))
        c = capon_spectrum(x, 1.0, fr, m)
        r = _mean_correlation(x, m)
        e = np.exp(2j * np.pi * np.outer(fr, np.arange(m)))
        top = np.einsum("fi,ij,fj->f", e.conj(), r, e).real / m**2
        low = correlation_eigenvalues(x, m)[-1] / (n - m + 1) / m
        assert np.all(c >= low * (1 - 1e-9))
        assert np.all(c <= top * (1 + 1e-9))


def test_fuzz_never_nan() -> None:
    rng = np.random.default_rng(1)
    for _ in range(3000):
        n = int(rng.integers(2, 12))
        x = rng.standard_normal(n) * np.ldexp(1.0, int(rng.integers(-1000, 1000)))
        x[rng.random(n) < 0.3] = 0
        m = int(rng.integers(2, n + 1))
        try:
            c = capon_spectrum(
                x, 1.0, [0.0, 0.25, 0.5], m, forward_backward=bool(rng.random() < 0.5)
            )
        except ValueError:
            continue
        assert np.all(c >= 0) and not np.any(np.isnan(c))
