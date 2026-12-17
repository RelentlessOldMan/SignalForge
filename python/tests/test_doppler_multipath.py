"""Time-varying multipath and Doppler multipath (conventions: Channel, Multipath; ADR 0933)."""

from __future__ import annotations

import math
from typing import Any

import numpy as np
import pytest

import signalforge as sf


def test_constant_rows_are_the_static_line() -> None:
    x = np.exp(0.3j * np.arange(25)) + 0.1
    gains = np.array([0.8 - 0.1j, 0.3j, -0.2 + 0.05j])
    delays = [0, 3, 3]
    np.testing.assert_allclose(
        sf.time_varying_multipath(x, delays, np.repeat(gains[:, None], 25, axis=1)),
        sf.multipath(x, delays, gains),
        rtol=0,
        atol=1e-15,
    )


def test_doppler_multipath_draws_each_path_in_order() -> None:
    x = np.arange(40) + 0.5j
    powers = [0.5, 0.3, 0.2]
    rng = np.random.default_rng(9)
    rows = [
        math.sqrt(p) * sf.doppler_fading(np.ones(40), 30.0, 1000.0, seed=rng, num_sinusoids=6)
        for p in powers
    ]
    np.testing.assert_array_equal(
        sf.doppler_multipath(x, [0, 2, 5], powers, 30.0, 1000.0, seed=9, num_sinusoids=6),
        sf.time_varying_multipath(x, [0, 2, 5], np.array(rows)),
    )


def test_path_powers_and_independence() -> None:
    # an impulse puts path i's gain at sample delays[i]: E|g_i|^2 = p_i, E[g_i conj(g_j)] = 0;
    # 4000 draws leave a standard error of p_i/63 on each power
    delays, powers = [0, 2, 5], [0.6, 0.3, 0.1]
    x = np.zeros(8)
    x[0] = 1
    rng = np.random.default_rng(4)
    acc = np.zeros((3, 3), dtype=np.complex128)
    draws = 4000
    for _ in range(draws):
        g = sf.doppler_multipath(x, delays, powers, 20.0, 1000.0, seed=rng)[delays]
        acc += np.outer(g, np.conj(g))
    acc /= draws
    np.testing.assert_allclose(np.diag(acc).real, powers, rtol=0.08)
    off = acc[~np.eye(3, dtype=bool)]
    assert np.max(np.abs(off)) < 0.03


def test_zero_power_path_is_silent() -> None:
    x = np.ones(10, dtype=np.complex128)
    y = sf.doppler_multipath(x, [0, 4], [0.0, 1.0], 20.0, 1000.0, seed=2)
    np.testing.assert_array_equal(y[:4], 0)


@pytest.mark.parametrize(
    ("delays", "gains", "match"),
    [
        ([], np.zeros((0, 2)), "delays"),
        ([-1], np.ones((1, 2)), "delays"),
        ([0.5], np.ones((1, 2)), "delays"),
        ([0, 1], np.ones((1, 2)), "gains"),
        ([0], np.ones((1, 3)), "gains"),
        ([0], np.ones(2), "gains"),
        ([0], [[1, math.nan]], "gains"),
        ([0], [[1, complex(0, math.inf)]], "gains"),
        ([[0]], np.ones((1, 2)), "delays"),
    ],
)
def test_time_varying_multipath_rejects(delays: Any, gains: Any, match: str) -> None:
    with pytest.raises(ValueError, match=match):
        sf.time_varying_multipath([1, 1j], delays, gains)


@pytest.mark.parametrize(
    ("kw", "match"),
    [
        ({"delays": []}, "delays"),
        ({"delays": [-1, 0]}, "delays"),
        ({"powers": [1.0]}, "powers"),
        ({"powers": [1.0, -0.5]}, "powers"),
        ({"powers": [1.0, math.inf]}, "powers"),
        ({"powers": [1.0, math.nan]}, "powers"),
        ({"doppler_hz": -1.0}, "doppler_hz"),
        ({"sample_rate": 0.0}, "sample_rate"),
        ({"num_sinusoids": 0}, "num_sinusoids"),
        ({"num_sinusoids": 2**20 + 1}, "num_sinusoids"),
        ({"seed": -1}, "seed"),
    ],
)
def test_doppler_multipath_rejects(kw: dict[str, Any], match: str) -> None:
    args: dict[str, Any] = {"delays": [0, 1], "powers": [0.5, 0.5], "doppler_hz": 10.0}
    args = {**args, "sample_rate": 100.0, "seed": 1, **kw}
    with pytest.raises(ValueError, match=match):
        sf.doppler_multipath([1, 1j], **args)
