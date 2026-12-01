"""Root-MUSIC frequencies (ADR 0674)."""

from __future__ import annotations

import numpy as np
import pytest

import signalforge as sf


@pytest.mark.parametrize("fb", [False, True])
def test_resolves_tones_closer_than_a_bin(fb: bool) -> None:
    rng = np.random.default_rng(7)
    k = np.arange(32)
    x = np.exp(2j * np.pi * 0.2 * k) + 0.8 * np.exp(2j * np.pi * 0.23 * k + 1.0)
    x = x + 0.01 * (rng.standard_normal(32) + 1j * rng.standard_normal(32))
    f = sf.root_music_frequencies(x, 1.0, 2, 12, forward_backward=fb)
    assert abs(f[0] - 0.2) < 0.003
    assert abs(f[1] - 0.23) < 0.003


def test_in_half_open_band_or_value_error() -> None:
    rng = np.random.default_rng(5)
    for _ in range(300):
        n = int(rng.integers(4, 24))
        m = int(rng.integers(2, n + 1))
        p = int(rng.integers(1, m))
        x = rng.standard_normal(n)
        if rng.random() < 0.5:
            x = x + 1j * rng.standard_normal(n)
        x = x * (rng.random(n) >= 0.2)
        if not np.any(x):
            x[0] = 1.0
        try:
            f = sf.root_music_frequencies(x, 8.0, p, m, forward_backward=bool(rng.random() < 0.5))
        except ValueError:
            # R of rank below p: the noise vectors are any in its null space, and one can drop
            # the polynomial below p roots (ADR 0674).
            continue
        assert f.shape == (p,)
        assert np.all(np.diff(f) >= 0)
        assert np.all((f > -4.0) & (f <= 4.0))
