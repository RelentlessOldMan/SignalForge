"""The blind multimodulus equalizer (conventions: Synchronization, Multimodulus equalizer; ADR
0929)."""

from __future__ import annotations

import cmath
import math
from typing import Any

import numpy as np
import pytest

import signalforge as sf

H = np.array([1, 0.35 - 0.2j, -0.1 + 0.05j])


def _quarter_turn_mse(y: np.ndarray, a: np.ndarray) -> float:
    # the multimodulus output is left with only a quarter-turn ambiguity
    return min(float(np.mean(np.abs(y * 1j**k - a) ** 2)) for k in range(4))


@pytest.mark.parametrize(
    ("mod", "bits", "modulus", "limit"), [("qpsk", 2, 0.5, 0.025), ("qam16", 4, 0.82, 0.04)]
)
def test_opens_the_eye_and_takes_out_the_turn(
    mod: str, bits: int, modulus: float, limit: float
) -> None:
    # measured in ADR 0929: 0.012 and 0.020 over the last 1000 of 3000
    rng = np.random.default_rng(2)
    mapper = {"qpsk": sf.qpsk_map, "qam16": sf.qam16_map}[mod]
    a = mapper(rng.integers(0, 2, bits * 3000).astype(np.uint8))
    x = np.convolve(a, H)[:3000] * np.exp(0.7j)
    r = sf.mma_equalizer(x, 7, 0.03, modulus=modulus)
    assert _quarter_turn_mse(r.symbols[2000:], a[2000:]) < limit
    assert _quarter_turn_mse(x[2000:], a[2000:]) > 0.5


def test_the_constant_modulus_equalizer_keeps_the_turn() -> None:
    rng = np.random.default_rng(2)
    a = sf.qpsk_map(rng.integers(0, 2, 2 * 3000).astype(np.uint8))
    x = np.convolve(a, H)[:3000] * np.exp(0.7j)
    assert _quarter_turn_mse(sf.cma_equalizer(x, 7, 0.03).symbols[2000:], a[2000:]) > 0.3


def test_one_tap_turns_back_a_rotation() -> None:
    rng = np.random.default_rng(3)
    a = sf.qpsk_map(rng.integers(0, 2, 2 * 600).astype(np.uint8))
    r = sf.mma_equalizer(a * cmath.exp(0.3j), 1, 0.2)
    w = r.taps[0] * cmath.exp(0.3j)
    assert min(abs(w * 1j**k - 1) for k in range(4)) < 1e-6


def test_one_tap_real_gain() -> None:
    rng = np.random.default_rng(4)
    a = sf.qpsk_map(rng.integers(0, 2, 2 * 20).astype(np.uint8))
    r = sf.mma_equalizer(1.7 * a, 1, 0.5)
    w = 1.0
    for _ in a:
        w *= 1 + 0.25 * (1 - (w * 1.7) ** 2)
    assert abs(r.taps[0] - w) < 1e-13
    assert abs(r.taps[0] - 1 / 1.7) < 1e-6


def test_error_is_per_axis() -> None:
    x = np.array([0.9 + 0.2j, -0.3 - 1.1j])
    r = sf.mma_equalizer(x, 1, 0.0)
    want = [complex(z.real * (0.5 - z.real**2), z.imag * (0.5 - z.imag**2)) for z in x]
    np.testing.assert_allclose(r.errors, want, rtol=0, atol=1e-16)
    np.testing.assert_array_equal(r.symbols, x)


@pytest.mark.parametrize(
    ("kw", "match"),
    [
        ({"modulus": 0.0}, "modulus"),
        ({"modulus": math.inf}, "modulus"),
        ({"step": 2.5}, "step"),
        ({"step": -0.1}, "step"),
        ({"initial_taps": [1, 0]}, "initial_taps"),
        ({"samples": [1, math.nan]}, "samples"),
    ],
)
def test_rejects(kw: dict[str, Any], match: str) -> None:
    with pytest.raises(ValueError, match=match):
        sf.mma_equalizer(**{"samples": [1, 1j, -1], "num_taps": 3, "step": 0.5, **kw})
