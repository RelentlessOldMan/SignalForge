"""Burg AR fit (conventions: Burg AR fit; ADR 0205)."""

from __future__ import annotations

import math

import numpy as np
import pytest

import signalforge as sf


def _ar1(n: int, phi: complex, seed: int, complex_noise: bool) -> np.ndarray:
    rng = np.random.default_rng(seed)
    w = rng.standard_normal(n) + (1j * rng.standard_normal(n) if complex_noise else 0)
    x = np.zeros(n, dtype=w.dtype)
    for i in range(1, n):
        x[i] = phi * x[i - 1] + w[i]
    return x


def test_recovers_a_real_ar1_model() -> None:
    fit = sf.burg(_ar1(20000, 0.7, 54, False), 1)
    assert fit.coefficients.dtype == np.float64
    assert abs(float(fit.coefficients[1]) + 0.7) < 0.02
    assert abs(fit.error - 1.0) < 0.05


def test_recovers_a_complex_ar1_model() -> None:
    phi = 0.6 * np.exp(0.8j)
    fit = sf.burg(_ar1(20000, phi, 55, True), 1)
    assert np.iscomplexobj(fit.coefficients)
    assert abs(complex(fit.coefficients[1]) + phi) < 0.02
    assert abs(fit.error - 2.0) < 0.1


def test_psd_uses_the_fit() -> None:
    x = _ar1(200, 0.5, 56, False)
    fit = sf.burg(x, 3)
    d = sf.burg_psd(x, 2.0, 3, nfft=16, one_sided=False)
    two = fit.error / (2.0 * np.abs(np.fft.fft(fit.coefficients, 16)) ** 2)
    assert np.allclose(d.psd, np.fft.fftshift(two), rtol=1e-12, atol=0)


@pytest.mark.parametrize("shift", [1000, -900])
@pytest.mark.parametrize("is_complex", [False, True])
def test_a_record_past_the_squares_fits_as_at_unit_scale(shift: int, is_complex: bool) -> None:
    # The squares of samples at 2^1000 or 2^-900 leave the doubles, but the fit does not depend
    # on scale: the same filter and reflections, the error times 2^(2 shift), +inf or 0 (ADR 0686)
    x = _ar1(64, 0.6 * np.exp(0.8j) if is_complex else 0.5, 58, is_complex)
    x = x / np.max(np.maximum(np.abs(x.real), np.abs(x.imag))) * 1.5
    base = sf.burg(x, 3)
    big = (
        np.ldexp(x.real, shift) + 1j * np.ldexp(x.imag, shift) if is_complex else np.ldexp(x, shift)
    )
    fit = sf.burg(big, 3)
    np.testing.assert_array_equal(fit.coefficients, base.coefficients)
    np.testing.assert_array_equal(fit.reflection, base.reflection)
    assert fit.error == (math.inf if shift > 0 else 0.0)


def test_complex_error_squares_the_parts() -> None:
    # ADR 0835: E1 = E0 (1 - (re^2 + im^2)), as in C#; abs(k)^2 rounded the hypot first, which
    # differs at this c
    c = 0.546875 + 0.140625j
    lev = sf.burg([1.0, c], 1)
    k = complex(lev.reflection[0])
    e0 = (1 + (c.real**2 + c.imag**2)) / 2
    assert lev.error == e0 * (1 - (k.real * k.real + k.imag * k.imag))
