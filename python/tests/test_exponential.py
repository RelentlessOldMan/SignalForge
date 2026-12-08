"""Exponential amplitudes (conventions: exponential amplitudes; ADR 0679)."""

import numpy as np
import pytest

from signalforge import exponential_amplitudes


def _columns(f: np.ndarray, fs: float, n: int) -> np.ndarray:
    return np.exp(2j * np.pi * np.outer(np.arange(n), f / fs))


def test_recovers_noiseless_exponentials() -> None:
    rng = np.random.default_rng(1)
    for _ in range(300):
        n = int(rng.integers(8, 80))
        k = int(rng.integers(1, 5))
        f = rng.permutation(np.arange(-n // 2, n // 2))[:k] / n + rng.uniform(-0.2, 0.2, k) / n
        a = rng.standard_normal(k) + 1j * rng.standard_normal(k)
        x = _columns(f, 1.0, n) @ a
        np.testing.assert_allclose(exponential_amplitudes(x, 1.0, f), a, rtol=0, atol=1e-9)


def test_residual_is_orthogonal_to_the_columns() -> None:
    rng = np.random.default_rng(2)
    for _ in range(100):
        n = int(rng.integers(10, 60))
        f = np.array([0.1, -0.23, 0.31]) * 500.0
        x = rng.standard_normal(n) + 1j * rng.standard_normal(n)
        e = _columns(f, 500.0, n)
        r = x - e @ exponential_amplitudes(x, 500.0, f)
        assert np.max(np.abs(e.conj().T @ r)) < 1e-12 * n * np.max(np.abs(x))


def test_real_samples_give_conjugate_pairs() -> None:
    x = np.cos(0.9 * np.arange(25) + 0.4) + 0.1 * np.random.default_rng(3).standard_normal(25)
    a = exponential_amplitudes(x, 1.0, [0.17, -0.17, 0.0])
    assert a[1] == pytest.approx(np.conj(a[0]), rel=1e-12, abs=0)
    assert abs(a[2].imag) < 1e-15


@pytest.mark.parametrize("k", [1, -1, 600, -600])
def test_scales_with_the_samples(k: int) -> None:
    rng = np.random.default_rng(4)
    x = rng.standard_normal(30) + 1j * rng.standard_normal(30)
    f = [0.05, 0.3, -0.4]
    a = exponential_amplitudes(x, 1.0, f)
    b = exponential_amplitudes(np.ldexp(x.real, k) + 1j * np.ldexp(x.imag, k), 1.0, f)
    np.testing.assert_array_equal(b.real, np.ldexp(a.real, k))
    np.testing.assert_array_equal(b.imag, np.ldexp(a.imag, k))


def test_fuzz_raises_only_value_error() -> None:
    rng = np.random.default_rng(5)
    for _ in range(2000):
        n = int(rng.integers(0, 10))
        x = rng.standard_normal(n) * np.ldexp(1.0, int(rng.integers(-1000, 1000)))
        f = rng.choice([0.0, 0.25, -0.75, 1.0, 0.5, -0.5, 1e300, 3.0], int(rng.integers(0, 4)))
        try:
            a = exponential_amplitudes(x, float(rng.choice([1.0, 2.0, 0.75])), f)
        except ValueError:
            continue
        assert a.shape == (len(f),)
