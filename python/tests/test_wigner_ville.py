"""Wigner-Ville distribution (conventions: Wigner-Ville distribution; ADR 0919)."""

import numpy as np
import pytest

import signalforge as sf


def test_shape_and_type() -> None:
    w = sf.wigner_ville(np.ones(7))
    assert w.shape == (7, 7)
    assert w.dtype == np.float64
    assert sf.wigner_ville(np.ones(7), nfft=12).shape == (7, 12)


def test_matches_direct_sum() -> None:
    rng = np.random.default_rng(1)
    x = rng.standard_normal(13) + 1j * rng.standard_normal(13)
    for m in (13, 8, 30, 1, 2):
        w = sf.wigner_ville(x, nfft=m)
        for n in range(13):
            lim = min(n, 12 - n, (m - 1) // 2)
            t = np.arange(-lim, lim + 1)
            r = x[n + t] * np.conj(x[n - t])
            k = np.arange(m)[:, None]
            want = np.real(np.sum(r * np.exp(-2j * np.pi * k * t / m), axis=1))
            np.testing.assert_allclose(w[n], want, rtol=0, atol=1e-11)


def test_chirp_tracks_instantaneous_frequency() -> None:
    n = np.arange(128)
    f0, rate = 0.05, 0.3 / 128
    x = np.exp(2j * np.pi * (f0 * n + rate * n * n / 2))
    w = sf.wigner_ville(x)
    for row in (32, 64, 96):
        # bin k is at k / (2M) cycles per sample
        assert np.argmax(w[row]) == round((f0 + rate * row) * 2 * 128)


def test_time_marginal_is_power() -> None:
    rng = np.random.default_rng(2)
    x = rng.standard_normal(16) + 1j * rng.standard_normal(16)
    w = sf.wigner_ville(x)
    np.testing.assert_allclose(w.sum(axis=1) / 16, np.abs(x) ** 2, rtol=1e-12, atol=1e-12)


def test_shift_in_time_shifts_rows() -> None:
    x = np.zeros(20, dtype=complex)
    x[3:7] = [1, -1j, 2, 0.5]
    y = np.roll(x, 5)
    np.testing.assert_allclose(
        sf.wigner_ville(y)[8:12], sf.wigner_ville(x)[3:7], rtol=0, atol=1e-12
    )


def test_real_input_matches_complex() -> None:
    x = np.array([1.0, -2.0, 0.5, 3.0, 0.25])
    np.testing.assert_array_equal(sf.wigner_ville(x), sf.wigner_ville(x + 0j))


@pytest.mark.parametrize(
    ("samples", "kwargs", "what"),
    [
        ([], {}, "samples"),
        ([[1.0, 2.0]], {}, "samples"),
        ([1.0, np.nan], {}, "samples"),
        ([1.0, 1j * np.inf], {}, "samples"),
        ([1.0, 2.0], {"nfft": 0}, "nfft"),
        ([1.0, 2.0], {"nfft": -1}, "nfft"),
        ([1.0, 2.0], {"nfft": 2.0}, "nfft"),
        ([1.0, np.nan], {"nfft": 0}, "samples"),
    ],
)
def test_bad_arguments(samples: object, kwargs: dict[str, object], what: str) -> None:
    with pytest.raises(ValueError, match=rf"^{what}"):
        sf.wigner_ville(samples, **kwargs)  # type: ignore[arg-type]
