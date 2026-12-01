"""MUSIC pseudospectrum (ADR 0664)."""

from __future__ import annotations

import numpy as np
import pytest

import signalforge as sf


def _two_close_tones(n: int) -> np.ndarray:
    rng = np.random.default_rng(7)
    k = np.arange(n)
    noise = 0.01 * (rng.standard_normal(n) + 1j * rng.standard_normal(n))
    return np.exp(2j * np.pi * 0.2 * k) + 0.8 * np.exp(2j * np.pi * 0.23 * k + 1.0) + noise


def test_resolves_tones_closer_than_a_bin() -> None:
    x = _two_close_tones(32)  # bin 1/32 ~ 0.031 > 0.03 apart
    f = np.linspace(0.1, 0.33, 2301)
    for fb in (False, True):
        p = sf.music_pseudospectrum(x, 1.0, f, 2, 12, forward_backward=fb)
        low, high = f < 0.215, f >= 0.215
        assert abs(f[low][np.argmax(p[low])] - 0.2) < 0.003
        assert abs(f[high][np.argmax(p[high])] - 0.23) < 0.003


def test_at_least_one_over_order() -> None:
    x = _two_close_tones(40)
    p = sf.music_pseudospectrum(x, 1.0, np.linspace(-0.5, 0.5, 501), 3, 9)
    assert np.all(p >= 1 / 9 * (1 - 1e-12))


def test_real_samples_equal_complex_with_zero_imaginary_part() -> None:
    noise = 0.05 * np.random.default_rng(2).standard_normal(30)
    x = np.cos(2 * np.pi * 0.17 * np.arange(30)) + noise
    f = np.array([-0.17, 0.0, 0.1, 0.17, 0.4])
    assert np.array_equal(
        sf.music_pseudospectrum(x, 1.0, f, 2, 7), sf.music_pseudospectrum(x + 0j, 1.0, f, 2, 7)
    )


@pytest.mark.parametrize(
    ("kwargs", "what"),
    [
        ({"order": 3.0}, "order"),
        ({"order": True}, "order"),
        ({"num_signals": 1.0}, "num_signals"),
        ({"samples": np.ones((2, 4))}, "one-dimensional"),
        ({"frequencies": [0.1 + 1j]}, "real"),
    ],
)
def test_rejects(kwargs: dict[str, object], what: str) -> None:
    args: dict[str, object] = {
        "samples": [1.0, 0.5, -0.25, 2.0],
        "sample_rate": 1.0,
        "frequencies": [0.1],
        "num_signals": 1,
        "order": 3,
    }
    args.update(kwargs)
    with pytest.raises(ValueError, match=what):
        sf.music_pseudospectrum(**args)  # type: ignore[arg-type]
