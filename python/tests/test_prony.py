"""Prony's method (ADR 0711)."""

from __future__ import annotations

import math
from typing import Any

import numpy as np
import pytest

import signalforge as sf


def ordered(poles: np.ndarray, amps: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    # the conventions' order: ascending angle in (-pi, pi], ties by magnitude
    angle = np.arctan2(poles.imag, poles.real)
    angle[angle == -math.pi] = math.pi
    i = np.lexsort((np.abs(poles), angle))
    return poles[i], amps[i]


@pytest.mark.parametrize("seed", range(6))
def test_recovers_random_modes(seed: int) -> None:
    rng = np.random.default_rng(711 + seed)
    p = 1 + seed % 4
    poles = rng.uniform(0.6, 1.05, p) * np.exp(
        2j * math.pi * (np.arange(p) + rng.uniform(0, 0.5, p)) / p
    )
    amps = rng.normal(size=p) + 1j * rng.normal(size=p)
    n = np.arange(4 * p + 3)
    x = (poles[None, :] ** n[:, None]) @ amps
    want_z, want_h = ordered(poles, amps)
    got = sf.prony(x, p)
    np.testing.assert_allclose(got.poles, want_z, rtol=0, atol=1e-10)
    np.testing.assert_allclose(got.amplitudes, want_h, rtol=0, atol=1e-9)


def test_real_damped_cosine_gives_conjugate_pairs() -> None:
    n = np.arange(20)
    z = 0.95 * np.exp(0.7j)
    x = 3.0 * (z**n * np.exp(0.4j)).real
    got = sf.prony(x, 2)
    np.testing.assert_allclose(got.poles, [np.conj(z), z], rtol=0, atol=1e-12)
    np.testing.assert_allclose(
        got.amplitudes, [1.5 * np.exp(-0.4j), 1.5 * np.exp(0.4j)], atol=1e-12
    )


def test_real_poles_are_real_and_ordered_by_magnitude() -> None:
    n = np.arange(10)
    x = 2.0 * 0.9**n + 0.3**n - 0.5 * 0.6**n
    got = sf.prony(x, 3)
    assert np.all(got.poles.imag == 0)
    np.testing.assert_allclose(got.poles.real, [0.3, 0.6, 0.9], atol=1e-10)
    np.testing.assert_allclose(got.amplitudes, [1.0, -0.5, 2.0], atol=1e-9)


@pytest.mark.parametrize("shift", [1000, -1000])
def test_scales_exactly(shift: int) -> None:
    x = np.array([1.0, 0.25, 1.5, -0.5, 0.75, 1.25, -1.0, 0.5])
    plain = sf.prony(x, 3)
    scaled = sf.prony(np.ldexp(x, shift), 3)
    np.testing.assert_array_equal(scaled.poles, plain.poles)
    want = np.ldexp(plain.amplitudes.real, shift) + 1j * np.ldexp(plain.amplitudes.imag, shift)
    np.testing.assert_array_equal(scaled.amplitudes, want)


def test_result_types() -> None:
    got = sf.prony([2.0, 1.0, 0.5, 0.25], 1)
    assert got.poles.dtype == np.complex128 and got.amplitudes.dtype == np.complex128
    assert got.poles.shape == (1,) and got.amplitudes.shape == (1,)


@pytest.mark.parametrize(
    ("samples", "order"),
    [
        ([1.0, 0.5, 0.25], 0),
        ([1.0, 0.5, 0.25], -1),
        ([1.0, 0.5, 0.25], 1.0),
        ([1.0, 0.5, 0.25], True),
        ([1.0, 0.5, 0.25], 2),
        ([], 1),
        ([1.0, math.nan, 0.25, 0.125], 1),
        ([1.0, 0.5, math.inf, 0.125], 1),
        ([0.0, 0.0, 0.0, 0.0], 1),
        ([0j, 0j, 0j, 0j, 0j], 2),
        ([[1.0, 0.5, 0.25]], 1),
        (["1", "0.5", "0.25"], 1),
        ([True, False, True], 1),
    ],
)
def test_bad_arguments_raise(samples: list[Any], order: int) -> None:
    with pytest.raises(ValueError):
        sf.prony(samples, order)
