"""Correlation eigenvalues (ADR 0672)."""

from __future__ import annotations

import numpy as np
import pytest

import signalforge as sf


def _record(n: int, complex_: bool) -> np.ndarray:
    rng = np.random.default_rng(4)
    x = rng.standard_normal(n)
    return x + 1j * rng.standard_normal(n) if complex_ else x


@pytest.mark.parametrize("complex_", [False, True])
@pytest.mark.parametrize("fb", [False, True])
def test_descending_and_sum_to_the_trace(complex_: bool, fb: bool) -> None:
    x, m = _record(30, complex_), 7
    lam = sf.correlation_eigenvalues(x, m, forward_backward=fb)
    assert lam.shape == (m,)
    assert np.all(np.diff(lam) <= 0)
    # trace R = sum over snapshots of |x_n|^2; forward-backward doubles it.
    snaps = np.lib.stride_tricks.sliding_window_view(x, m)
    trace = float(np.sum(np.abs(snaps) ** 2)) * (2 if fb else 1)
    assert lam.sum() == pytest.approx(trace, rel=1e-12, abs=0)
    assert lam[-1] > 0


def test_scale_by_two_to_the_k() -> None:
    x = _record(20, True)
    lam = sf.correlation_eigenvalues(x, 5)
    np.testing.assert_array_equal(
        sf.correlation_eigenvalues(np.ldexp(x.real, 300) + 1j * np.ldexp(x.imag, 300), 5),
        np.ldexp(lam, 600),
    )


def test_tones_stand_above_the_noise_floor() -> None:
    # Two complex tones in light noise: two large eigenvalues, the rest near the noise power.
    rng = np.random.default_rng(9)
    k = np.arange(64)
    x = np.exp(2j * np.pi * 0.1 * k) + np.exp(2j * np.pi * 0.3 * k + 1)
    x = x + 0.01 * (rng.standard_normal(64) + 1j * rng.standard_normal(64))
    lam = sf.correlation_eigenvalues(x, 8)
    assert lam[1] > 1e3 * lam[2]


def test_overflow_is_value_error() -> None:
    with pytest.raises(ValueError, match="overflow"):
        sf.correlation_eigenvalues([0.0, 2.0**600, 0.0], 2)
