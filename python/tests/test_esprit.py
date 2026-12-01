"""ESPRIT frequencies (ADR 0670)."""

from __future__ import annotations

import numpy as np
import pytest

import signalforge as sf


def _two_close_tones(n: int) -> np.ndarray:
    rng = np.random.default_rng(7)
    k = np.arange(n)
    noise = 0.01 * (rng.standard_normal(n) + 1j * rng.standard_normal(n))
    return np.exp(2j * np.pi * 0.2 * k) + 0.8 * np.exp(2j * np.pi * 0.23 * k + 1.0) + noise


@pytest.mark.parametrize("tls", [False, True])
@pytest.mark.parametrize("fb", [False, True])
def test_resolves_tones_closer_than_a_bin(fb: bool, tls: bool) -> None:
    f = sf.esprit_frequencies(
        _two_close_tones(32), 1.0, 2, 12, forward_backward=fb, total_least_squares=tls
    )
    assert abs(f[0] - 0.2) < 0.003
    assert abs(f[1] - 0.23) < 0.003


def test_real_samples_give_conjugate_pairs() -> None:
    rng = np.random.default_rng(3)
    k = np.arange(40)
    x = (
        np.cos(2 * np.pi * 0.11 * k)
        + 0.5 * np.cos(2 * np.pi * 0.3 * k + 1)
        + rng.normal(0, 0.1, 40)
    )
    for fb in (False, True):
        f = sf.esprit_frequencies(x, 1.0, 4, 10, forward_backward=fb)
        assert np.allclose(f, -f[::-1], rtol=0, atol=1e-12)


def test_in_half_open_band() -> None:
    rng = np.random.default_rng(5)
    for _ in range(200):
        n = int(rng.integers(4, 24))
        m = int(rng.integers(2, n + 1))
        p = int(rng.integers(1, m))
        x = rng.standard_normal(n)
        if rng.random() < 0.5:
            x = x + 1j * rng.standard_normal(n)
        f = sf.esprit_frequencies(x, 8.0, p, m, forward_backward=bool(rng.random() < 0.5))
        assert f.shape == (p,)
        assert np.all(np.diff(f) >= 0)
        assert np.all((f > -4.0) & (f <= 4.0))


@pytest.mark.parametrize(
    ("kwargs", "what"),
    [
        ({"order": 3.0}, "order"),
        ({"order": True}, "order"),
        ({"num_signals": 1.0}, "num_signals"),
        ({"samples": np.ones((2, 4))}, "one-dimensional"),
    ],
)
def test_rejects(kwargs: dict[str, object], what: str) -> None:
    args: dict[str, object] = {
        "samples": [1.0, 0.5, -0.25, 2.0],
        "sample_rate": 1.0,
        "num_signals": 1,
        "order": 3,
    }
    args.update(kwargs)
    with pytest.raises(ValueError, match=what):
        sf.esprit_frequencies(**args)  # type: ignore[arg-type]


@pytest.mark.parametrize("tls", [False, True])
@pytest.mark.parametrize("spread", [20, 1000])
def test_records_with_zeros_and_wide_range_give_values_or_value_error(
    spread: int, tls: bool
) -> None:
    # Up to 30% zero samples, magnitudes 2^-spread..2^spread: ESPRIT returns frequencies in
    # (-fs/2, fs/2] or raises ValueError, nothing else (ADR 0671).
    rng = np.random.default_rng(1)
    for _ in range(1500):
        n = int(rng.integers(3, 30))
        m = int(rng.integers(2, n + 1))
        p = int(rng.integers(1, m))
        x = np.ldexp(rng.random(n) - 0.5, rng.integers(-spread, spread + 1, n))
        x = x * (rng.random(n) >= 0.3)
        if rng.random() < 0.5:
            x = x + 1j * np.ldexp(rng.random(n) - 0.5, rng.integers(-spread, spread + 1, n))
        if not np.any(x):
            x[0] = 1.0
        try:
            f = sf.esprit_frequencies(
                x, 8.0, p, m, forward_backward=bool(rng.random() < 0.5), total_least_squares=tls
            )
        except ValueError:
            continue
        assert np.all((f > -4.0) & (f <= 4.0))
