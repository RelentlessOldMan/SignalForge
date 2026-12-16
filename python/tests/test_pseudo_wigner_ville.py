"""Pseudo Wigner-Ville distribution (conventions: Pseudo Wigner-Ville distribution; ADR 0920)."""

import numpy as np
import pytest

import signalforge as sf


def test_a_wide_window_of_ones_is_the_wigner_ville() -> None:
    rng = np.random.default_rng(1)
    x = rng.standard_normal(15) + 1j * rng.standard_normal(15)
    for m in (15, 8, 31):
        np.testing.assert_array_equal(
            sf.pseudo_wigner_ville(x, np.ones(31), nfft=m), sf.wigner_ville(x, nfft=m)
        )


def test_matches_direct_sum() -> None:
    rng = np.random.default_rng(2)
    x = rng.standard_normal(12) + 1j * rng.standard_normal(12)
    h = rng.standard_normal(7)
    for m in (12, 5, 20, 1):
        w = sf.pseudo_wigner_ville(x, h, nfft=m)
        assert w.shape == (12, m)
        assert w.dtype == np.float64
        for n in range(12):
            lim = min(n, 11 - n, 3, (m - 1) // 2)
            t = np.arange(-lim, lim + 1)
            r = h[3 + t] * x[n + t] * np.conj(x[n - t])
            k = np.arange(m)[:, None]
            want = np.real(np.sum(r * np.exp(-2j * np.pi * k * t / m), axis=1))
            np.testing.assert_allclose(w[n], want, rtol=0, atol=1e-12)


def test_window_suppresses_cross_terms() -> None:
    # two pulses 68 samples apart: their cross term sits midway, at row 64, and needs lags near
    # 34, which a lag window of 31 leaves out
    n = np.arange(128)
    env = np.exp(-(((n - 30) / 6) ** 2)) + np.exp(-(((n - 98) / 6) ** 2))
    x = env * np.exp(2j * np.pi * 0.1 * n)
    full = sf.wigner_ville(x)
    short = sf.pseudo_wigner_ville(x, sf.window("hann", 31, symmetric=True))
    assert np.abs(full[64]).max() > 0.5 * full.max()
    assert np.abs(short[64]).max() < 1e-6 * short.max()


def test_impulse_takes_the_centre_weight() -> None:
    x = np.zeros(7)
    x[3] = 2.0
    w = sf.pseudo_wigner_ville(x, [0.1, 0.3, 0.6, 0.3, 0.1])
    np.testing.assert_array_equal(w[3], np.full(7, 2.4))
    assert not np.any(np.delete(w, 3, axis=0))


@pytest.mark.parametrize(
    ("samples", "window", "kwargs", "what"),
    [
        ([], [1.0], {}, "samples"),
        ([[1.0, 2.0]], [1.0], {}, "samples"),
        ([1.0, np.nan], [1.0], {}, "samples"),
        ([1.0, 1j * np.inf], [1.0], {}, "samples"),
        ([1.0, 2.0], [], {}, "lag_window"),
        ([1.0, 2.0], [[1.0]], {}, "lag_window"),
        ([1.0, 2.0], [1.0, 1.0], {}, "lag_window"),
        ([1.0, 2.0], [1.0, np.nan, 1.0], {}, "lag_window"),
        ([1.0, 2.0], [1j], {}, "lag_window"),
        ([1.0, 2.0], [1.0], {"nfft": 0}, "nfft"),
        ([1.0, 2.0], [1.0], {"nfft": 1.5}, "nfft"),
        ([1.0, np.nan], [1.0, 1.0], {}, "samples"),
        ([1.0, 2.0], [1.0, 1.0], {"nfft": 0}, "lag_window"),
    ],
)
def test_bad_arguments(
    samples: object, window: object, kwargs: dict[str, object], what: str
) -> None:
    with pytest.raises(ValueError, match=rf"^{what}"):
        sf.pseudo_wigner_ville(samples, window, **kwargs)  # type: ignore[arg-type]
