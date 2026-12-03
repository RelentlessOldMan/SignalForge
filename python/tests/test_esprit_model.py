"""ESPRIT model of damped exponentials (ADR 0712)."""

from __future__ import annotations

import math
from typing import Any

import numpy as np
import pytest

import signalforge as sf

_POLES = np.array([0.97 * np.exp(0.6j), 0.9 * np.exp(-1.7j)])
_AMPS = np.array([1.0 + 0.5j, -0.8j])


def modes(n: int) -> np.ndarray:
    return np.asarray((_POLES[None, :] ** np.arange(n)[:, None]) @ _AMPS)


def test_less_biased_than_prony_with_noise() -> None:
    rng = np.random.default_rng(712)
    x0 = modes(64)
    want = np.sort_complex(_POLES)
    errs: dict[str, list[float]] = {"esprit": [], "prony": []}
    for _ in range(40):
        noise = 0.05 * (rng.normal(size=64) + 1j * rng.normal(size=64))
        x = x0 + noise
        e = sf.esprit_model(x, 2, 24)
        p = sf.prony(x, 2)
        errs["esprit"].append(float(np.max(np.abs(np.sort_complex(e.poles) - want))))
        errs["prony"].append(float(np.max(np.abs(np.sort_complex(p.poles) - want))))
    esprit, prony = np.mean(errs["esprit"]), np.mean(errs["prony"])
    assert esprit < 0.01
    assert esprit < prony / 3


@pytest.mark.parametrize("tls", [False, True])
def test_angles_are_esprit_frequencies(tls: bool) -> None:
    rng = np.random.default_rng(3)
    x = modes(40) + 0.01 * rng.normal(size=40)
    m = sf.esprit_model(x, 2, 12, total_least_squares=tls)
    f = sf.esprit_frequencies(x, 8.0, 2, 12, total_least_squares=tls)
    got = np.sort(8.0 * np.arctan2(m.poles.imag, m.poles.real) / (2 * math.pi))
    np.testing.assert_array_equal(got, f)


def test_agrees_with_prony_on_exact_modes() -> None:
    x = modes(30)
    e = sf.esprit_model(x, 2, 10)
    p = sf.prony(x, 2)
    np.testing.assert_allclose(e.poles, p.poles, rtol=0, atol=1e-12)
    np.testing.assert_allclose(e.amplitudes, p.amplitudes, rtol=0, atol=1e-11)


def test_real_samples_give_conjugate_pairs_and_real_poles() -> None:
    n = np.arange(30)
    x = 2.0 * (0.95**n) * np.cos(0.4 * n + 0.3) + 0.5 * 0.8**n
    m = sf.esprit_model(x, 3, 8)
    np.testing.assert_allclose(
        m.poles, [0.95 * np.exp(-0.4j), 0.8, 0.95 * np.exp(0.4j)], atol=1e-12
    )
    assert m.poles[1].imag == 0
    np.testing.assert_allclose(m.amplitudes, [np.exp(-0.3j), 0.5, np.exp(0.3j)], rtol=0, atol=1e-11)


@pytest.mark.parametrize(
    ("samples", "num_signals", "order"),
    [
        ([1.0, 0.5, 0.25, 0.125], 1, 1),
        ([1.0, 0.5, 0.25, 0.125], 1, 5),
        ([1.0, 0.5, 0.25, 0.125], 0, 2),
        ([1.0, 0.5, 0.25, 0.125], 2, 2),
        ([1.0, 0.5, 0.25, 0.125], 1.0, 2),
        ([], 1, 2),
        ([1.0, math.nan, 0.25, 0.125], 1, 2),
        ([0.0, 0.0, 0.0, 0.0], 1, 2),
        ([[1.0, 0.5, 0.25]], 1, 2),
        (["1", "0.5", "0.25"], 1, 2),
    ],
)
def test_bad_arguments_raise(samples: list[Any], num_signals: int, order: int) -> None:
    with pytest.raises(ValueError):
        sf.esprit_model(samples, num_signals, order)
