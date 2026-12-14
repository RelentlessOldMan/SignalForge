"""Minimum phase from the cepstrum (conventions: Minimum phase; ADR 0153)."""

from __future__ import annotations

import math

import numpy as np
import pytest

import signalforge as sf

# Zeros at radii 0.5 to 2, none near the unit circle, so 1024 bins alias far below 1e-12.
X = np.real(np.poly([0.5, -2.0, 1.6j, -1.6j, 0.7 + 0.3j, 0.7 - 0.3j]))


def test_magnitude_is_kept() -> None:
    y = sf.minimum_phase(X, 1024)
    assert np.abs(np.fft.fft(y)) == pytest.approx(np.abs(np.fft.fft(X, 1024)), abs=1e-10)


def test_partial_energies_are_at_least_the_inputs() -> None:
    y = sf.minimum_phase(X, 1024)
    assert np.all(np.cumsum(y[: X.size] ** 2) >= np.cumsum(X**2) - 1e-10)
    assert np.max(np.abs(y[X.size :])) < 1e-10


def test_leading_taps_are_minimum_phase() -> None:
    y = sf.minimum_phase(X, 1024)
    assert np.all(np.abs(np.roots(y[: X.size])) < 1)


def test_complex_is_rejected() -> None:
    with pytest.raises(ValueError, match="real"):
        sf.minimum_phase([1.0 + 1j, 0.5])


def test_rejects_a_record_whose_default_nfft_passes_two_to_the_thirty() -> None:
    # past 2^27 samples the default, a power of two at least 8N, would be 2^31 or more, the
    # FFT length C# cannot hold; both refuse it and ask for nfft (a view: nothing is held)
    with pytest.raises(ValueError, match="pass nfft"):
        sf.minimum_phase(np.broadcast_to(1.0, (2**27 + 1,)))


@pytest.mark.parametrize("j", [1022, -1040])
def test_scaled_samples_scale_the_result(j: int) -> None:
    # ADR 0822: near the largest double a bin passed it, and subnormal bins lost digits
    x = np.array(
        [0.25, -1.25, 0.75, 2.125, -0.375, 0.0625, 1.75, -0.875, 0.625]
    )  # dyadic, so exact at every scale used
    y = sf.minimum_phase(x, 256)
    got = sf.minimum_phase(np.ldexp(x, j), 256)
    # a result below 2^-1022 rounds to a multiple of 2^-1074
    tol = max(1e-12 * float(np.max(np.abs(y))), math.ldexp(1, -1074 - j))
    assert np.ldexp(got, -j) == pytest.approx(y, abs=tol)
