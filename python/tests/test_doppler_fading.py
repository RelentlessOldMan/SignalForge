"""Sum-of-sinusoids Doppler fading (conventions: Channel, Doppler fading; ADR 0931)."""

from __future__ import annotations

import math
from typing import Any

import numpy as np
import pytest

import signalforge as sf


def _j0(x: float) -> float:
    # the power series, ample for |x| < 10
    return sum((-0.25 * x * x) ** k / math.factorial(k) ** 2 for k in range(40))


def test_one_sinusoid_is_a_frequency_offset() -> None:
    x = np.exp(0.3j * np.arange(30))
    np.testing.assert_allclose(
        sf.sinusoid_fading(x, 70.0, 1000.0, [0.4], [0.9]),
        sf.frequency_offset(x, 70.0 * math.cos(0.4), 1000.0, 0.9),
        rtol=0,
        atol=1e-12,
    )


def test_long_record_stays_accurate() -> None:
    # f = 1/8 exactly: the cycles are reduced before they become radians
    g = sf.sinusoid_fading(np.ones(2_000_000), 125.0, 1000.0, [0.0], [0.0])
    n = np.arange(1_999_990, 2_000_000)
    np.testing.assert_allclose(g[n], np.exp(2j * math.pi * (n % 8) / 8), rtol=0, atol=1e-15)


def test_doppler_fading_draws_the_angles_and_phases() -> None:
    rng = np.random.default_rng(5)
    theta = rng.uniform(-math.pi, math.pi)
    phases = rng.uniform(-math.pi, math.pi, 6)
    angles = (2 * math.pi * np.arange(1, 7) + theta) / 6
    x = np.arange(20) + 1j
    np.testing.assert_array_equal(
        sf.doppler_fading(x, 40.0, 1000.0, seed=5, num_sinusoids=6),
        sf.sinusoid_fading(x, 40.0, 1000.0, angles, phases),
    )


def test_autocorrelation_is_bessel_j0() -> None:
    # E[g[k] conj(g[0])] = J0(2 pi fd k/fs) exactly; 4000 draws leave a standard error near 0.016
    fd, fs, lags = 50.0, 1000.0, 41
    acc = np.zeros(lags, dtype=np.complex128)
    power = 0.0
    rng = np.random.default_rng(11)
    draws = 4000
    for _ in range(draws):
        g = sf.doppler_fading(np.ones(lags), fd, fs, seed=rng)
        acc += g * np.conj(g[0])
        power += float(np.mean(np.abs(g) ** 2))
    acc /= draws
    want = [_j0(2 * math.pi * fd * k / fs) for k in range(lags)]
    np.testing.assert_allclose(acc.real, want, rtol=0, atol=0.08)
    np.testing.assert_allclose(acc.imag, 0.0, rtol=0, atol=0.08)
    assert abs(power / draws - 1) < 0.05


def test_seeded_runs_repeat() -> None:
    a = sf.doppler_fading(np.ones(50), 30.0, 1000.0, seed=3)
    b = sf.doppler_fading(np.ones(50), 30.0, 1000.0, seed=3)
    np.testing.assert_array_equal(a, b)


@pytest.mark.parametrize(
    ("kw", "match"),
    [
        ({"angles": [0.0, 1.0], "phases": [0.0]}, "same length"),
        ({"angles": [], "phases": []}, "angles"),
        ({"doppler_hz": -1.0}, "doppler_hz"),
        ({"doppler_hz": math.nan}, "doppler_hz"),
        ({"doppler_hz": 1e300, "sample_rate": 1e-10}, "doppler_hz"),
        ({"sample_rate": 0.0}, "sample_rate"),
        ({"angles": [math.nan]}, "angles"),
        ({"phases": [math.inf]}, "phases"),
        ({"angles": [[0.0]], "phases": [[0.0]]}, "angles"),
        ({"samples": [[1.0]]}, "samples"),
    ],
)
def test_sinusoid_fading_rejects(kw: dict[str, Any], match: str) -> None:
    args: dict[str, Any] = {"samples": [1, 1j], "doppler_hz": 10.0, "sample_rate": 100.0}
    with pytest.raises(ValueError, match=match):
        sf.sinusoid_fading(**{**args, "angles": [0.0], "phases": [0.0], **kw})


def test_num_sinusoids_up_to_the_cap() -> None:
    # 1 and 2^20 sinusoids are taken (ADR 0947); 0 and 2^20 + 1 raise (below)
    x = np.ones(2)
    assert np.all(np.isfinite(sf.doppler_fading(x, 10.0, 100.0, seed=1, num_sinusoids=1)))
    m = 2**20
    assert np.all(np.isfinite(sf.doppler_fading(x, 10.0, 100.0, seed=1, num_sinusoids=m)))
    assert np.all(
        np.isfinite(sf.rician_doppler_fading(x, 10.0, 100.0, 2.0, seed=1, num_sinusoids=m))
    )
    assert np.all(
        np.isfinite(sf.doppler_multipath(x, [0], [1.0], 10.0, 100.0, seed=1, num_sinusoids=m))
    )


@pytest.mark.parametrize(
    ("kw", "match"),
    [
        ({"num_sinusoids": 0}, "num_sinusoids"),
        ({"num_sinusoids": 2**20 + 1}, "num_sinusoids"),
        ({"doppler_hz": -1.0}, "doppler_hz"),
        ({"sample_rate": math.inf}, "sample_rate"),
        ({"seed": -1}, "seed"),
    ],
)
def test_doppler_fading_rejects(kw: dict[str, Any], match: str) -> None:
    args: dict[str, Any] = {"samples": [1, 1j], "doppler_hz": 10.0, "sample_rate": 100.0}
    with pytest.raises(ValueError, match=match):
        sf.doppler_fading(**{**args, "seed": 1, **kw})
