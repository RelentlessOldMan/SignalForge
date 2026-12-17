"""Rician Doppler fading (conventions: Channel, Doppler fading; ADR 0932)."""

from __future__ import annotations

import cmath
import math
from typing import Any

import numpy as np
import pytest

import signalforge as sf


def _j0(x: float) -> float:
    # the power series, ample for |x| < 10
    return sum((-0.25 * x * x) ** k / math.factorial(k) ** 2 for k in range(40))


def test_infinite_k_is_the_line_of_sight() -> None:
    x = np.exp(0.3j * np.arange(30))
    np.testing.assert_array_equal(
        sf.rician_doppler_fading(x, 70.0, 1000.0, math.inf, seed=1, los_angle=0.4),
        sf.sinusoid_fading(x, 70.0, 1000.0, [0.4], [0.0]),
    )


def test_zero_k_is_the_scatter() -> None:
    x = np.arange(20) + 1j
    np.testing.assert_array_equal(
        sf.rician_doppler_fading(x, 40.0, 1000.0, 0.0, seed=5, num_sinusoids=6),
        sf.doppler_fading(x, 40.0, 1000.0, seed=5, num_sinusoids=6),
    )


def test_mixes_line_of_sight_and_scatter() -> None:
    x = np.arange(20) + 1j
    los = sf.sinusoid_fading(x, 40.0, 1000.0, [1.2], [0.0])
    scatter = sf.doppler_fading(x, 40.0, 1000.0, seed=5)
    np.testing.assert_allclose(
        sf.rician_doppler_fading(x, 40.0, 1000.0, 3.0, seed=5, los_angle=1.2),
        math.sqrt(0.75) * los + 0.5 * scatter,
        rtol=0,
        atol=1e-15,
    )


def test_autocorrelation() -> None:
    # E[g[k] conj(g[0])] = K/(K+1) e^(j 2 pi f0 k) + J0(2 pi fd k/fs)/(K+1), f0 = fd cos(a0)/fs;
    # the scatter's quarter share leaves a standard error near 0.008 over 4000 draws
    fd, fs, lags, k, a0 = 50.0, 1000.0, 41, 3.0, 0.5
    acc = np.zeros(lags, dtype=np.complex128)
    rng = np.random.default_rng(11)
    draws = 4000
    for _ in range(draws):
        g = sf.rician_doppler_fading(np.ones(lags), fd, fs, k, seed=rng, los_angle=a0)
        acc += g * np.conj(g[0])
    acc /= draws
    f0 = fd * math.cos(a0) / fs
    want = [
        0.75 * cmath.exp(2j * math.pi * f0 * n) + 0.25 * _j0(2 * math.pi * fd * n / fs)
        for n in range(lags)
    ]
    np.testing.assert_allclose(acc, want, rtol=0, atol=0.04)


@pytest.mark.parametrize(
    ("kw", "match"),
    [
        ({"k_factor": -1.0}, "k_factor"),
        ({"k_factor": math.nan}, "k_factor"),
        ({"k_factor": "3"}, "k_factor"),
        ({"k_factor": 10**400}, "k_factor"),  # an int past the doubles (ADR 0944)
        ({"los_angle": math.nan}, "los_angle"),
        ({"los_angle": math.inf, "k_factor": math.inf}, "los_angle"),
        ({"num_sinusoids": 0, "k_factor": math.inf}, "num_sinusoids"),
        ({"num_sinusoids": 2**20 + 1, "k_factor": math.inf}, "num_sinusoids"),
        ({"seed": -1, "k_factor": math.inf}, "seed"),
        ({"doppler_hz": -1.0}, "doppler_hz"),
        ({"sample_rate": 0.0}, "sample_rate"),
    ],
)
def test_rejects(kw: dict[str, Any], match: str) -> None:
    args: dict[str, Any] = {"samples": [1, 1j], "doppler_hz": 10.0, "sample_rate": 100.0}
    with pytest.raises(ValueError, match=match):
        sf.rician_doppler_fading(**{**args, "k_factor": 2.0, "seed": 1, **kw})
