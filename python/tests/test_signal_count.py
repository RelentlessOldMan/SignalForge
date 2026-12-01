"""Signal count selection (ADR 0673)."""

from __future__ import annotations

import numpy as np
import pytest

import signalforge as sf


@pytest.mark.parametrize("fb", [False, True])
def test_counts_two_tones_in_noise(fb: bool) -> None:
    rng = np.random.default_rng(9)
    k = np.arange(200)
    x = np.exp(2j * np.pi * 0.1 * k) + 0.5 * np.exp(2j * np.pi * 0.3 * k + 1)
    x = x + 0.1 * (rng.standard_normal(200) + 1j * rng.standard_normal(200))
    m = 10
    lam = sf.correlation_eigenvalues(x, m, forward_backward=fb)
    sel = sf.signal_count_selection(lam, x.size - m + 1)
    assert sel.mdl_count == 2
    assert sel.aic_count >= 2
    assert sel.aic.shape == sel.mdl.shape == (m,)


def test_white_noise_counts_zero() -> None:
    rng = np.random.default_rng(2)
    x = rng.standard_normal(4000) + 1j * rng.standard_normal(4000)
    lam = sf.correlation_eigenvalues(x, 6)
    assert sf.signal_count_selection(lam, 4000 - 6 + 1).mdl_count == 0


def test_scale_free() -> None:
    lam = np.array([9.0, 3.0, 1.2, 1.0, 0.9])
    a = sf.signal_count_selection(lam, 40)
    b = sf.signal_count_selection(np.ldexp(lam, 700), 40)
    np.testing.assert_allclose(b.aic, a.aic, rtol=1e-12, atol=1e-9)
    np.testing.assert_allclose(b.mdl, a.mdl, rtol=1e-12, atol=1e-9)
