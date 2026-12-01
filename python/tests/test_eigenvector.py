"""Eigenvector-method pseudospectrum (ADR 0677)."""

from __future__ import annotations

import numpy as np
import pytest

import signalforge as sf


@pytest.mark.parametrize("fb", [False, True])
def test_resolves_tones_closer_than_a_bin(fb: bool) -> None:
    rng = np.random.default_rng(7)
    k = np.arange(32)
    x = np.exp(2j * np.pi * 0.2 * k) + 0.8 * np.exp(2j * np.pi * 0.23 * k + 1.0)
    x = x + 0.01 * (rng.standard_normal(32) + 1j * rng.standard_normal(32))
    grid = np.linspace(-0.5, 0.5, 2001)
    p = sf.eigenvector_pseudospectrum(x, 1.0, grid, 2, 12, forward_backward=fb)
    peaks = [i for i in range(1, grid.size - 1) if p[i - 1] < p[i] >= p[i + 1]]
    top = sorted(grid[sorted(peaks, key=lambda i: p[i])[-2:]])
    assert abs(top[0] - 0.2) < 0.003
    assert abs(top[1] - 0.23) < 0.003


def test_real_samples_give_an_even_pseudospectrum() -> None:
    rng = np.random.default_rng(3)
    k = np.arange(40)
    x = np.cos(2 * np.pi * 0.11 * k) + 0.5 * np.cos(2 * np.pi * 0.3 * k + 1)
    x = x + 0.2 * (rng.random(40) - 0.5)
    f = np.linspace(0.01, 0.49, 25)
    a = sf.eigenvector_pseudospectrum(x, 1.0, f, 4, 10)
    b = sf.eigenvector_pseudospectrum(x, 1.0, -f, 4, 10)
    np.testing.assert_allclose(a, b, rtol=1e-9)


@pytest.mark.parametrize("k", [-400, -1, 1, 400])
def test_scales_with_the_square_of_the_samples(k: int) -> None:
    rng = np.random.default_rng(4)
    x = rng.standard_normal(30) + 1j * rng.standard_normal(30)
    f = np.linspace(-0.5, 0.5, 11)
    a = sf.eigenvector_pseudospectrum(x, 1.0, f, 3, 8)
    b = sf.eigenvector_pseudospectrum(np.ldexp(x.real, k) + 1j * np.ldexp(x.imag, k), 1.0, f, 3, 8)
    np.testing.assert_array_equal(b, np.ldexp(a, 2 * k))


def test_at_least_music_times_the_smallest_noise_eigenvalue() -> None:
    # 1/sum |e^H v|^2/lambda >= lambda_min / sum |e^H v|^2, equal when the noise eigenvalues tie.
    rng = np.random.default_rng(6)
    for _ in range(200):
        n = int(rng.integers(4, 30))
        m = int(rng.integers(2, (n + 1) // 2 + 1))  # at least m snapshots: R has full rank
        p = int(rng.integers(1, m))
        x = rng.standard_normal(n) + 1j * rng.standard_normal(n)
        f = rng.uniform(-0.5, 0.5, 9)
        lam = sf.correlation_eigenvalues(x, m)
        ev = sf.eigenvector_pseudospectrum(x, 1.0, f, p, m)
        music = sf.music_pseudospectrum(x, 1.0, f, p, m)
        assert np.all(ev >= lam[-1] * music * (1 - 1e-9))
        assert np.all(ev <= lam[p] * music * (1 + 1e-9))


def test_nonnegative_or_value_error() -> None:
    rng = np.random.default_rng(1)
    f = np.linspace(-4.0, 4.0, 17)
    for _ in range(6000):
        n = int(rng.integers(3, 24))
        m = int(rng.integers(2, n + 1))
        p = int(rng.integers(1, m))
        x = rng.standard_normal(n) * 2.0 ** rng.integers(-1000, 1001, n)
        if rng.random() < 0.5:
            x = x + 1j * rng.standard_normal(n) * 2.0 ** rng.integers(-1000, 1001, n)
        x = x * (rng.random(n) >= 0.3)
        if not np.any(x):
            continue
        try:
            v = sf.eigenvector_pseudospectrum(
                x, 8.0, f, p, m, forward_backward=bool(rng.random() < 0.5)
            )
        except ValueError:
            continue  # a noise eigenvalue that is not positive (ADR 0677)
        assert v.shape == f.shape
        assert np.all(v >= 0)
        assert not np.any(np.isnan(v))
