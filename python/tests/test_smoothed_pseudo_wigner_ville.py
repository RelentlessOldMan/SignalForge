"""Smoothed pseudo Wigner-Ville distribution (conventions: Smoothed pseudo Wigner-Ville
distribution; ADR 0921)."""

import numpy as np
import pytest

import signalforge as sf


def _random(n: int, seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    return rng.standard_normal(n) + 1j * rng.standard_normal(n)


@pytest.mark.parametrize("nfft", [None, 5, 30])
def test_time_window_of_one_is_the_pseudo(nfft: int | None) -> None:
    x = _random(13, 1)
    h = np.array([0.1, 0.4, 1.0, 0.7, -0.2])
    a = sf.smoothed_pseudo_wigner_ville(x, h, [1.0], nfft)
    assert np.array_equal(a, sf.pseudo_wigner_ville(x, h, nfft))


def test_scaled_time_window_of_one() -> None:
    x = _random(9, 2)
    h = np.ones(5)
    assert np.allclose(
        sf.smoothed_pseudo_wigner_ville(x, h, [2.5]),
        2.5 * sf.pseudo_wigner_ville(x, h),
        rtol=1e-14,
        atol=1e-13,
    )


@pytest.mark.parametrize("m", [11, 4, 19, 1])
def test_direct_sum(m: int) -> None:
    x = _random(11, 3)
    h = np.random.default_rng(4).standard_normal(7)
    g = np.random.default_rng(5).standard_normal(5)
    w = sf.smoothed_pseudo_wigner_ville(x, h, g, m)
    want = np.zeros((11, m))
    for n in range(11):
        for p in range(-2, 3):
            c = n + p
            if not 0 <= c < 11:
                continue
            lim = min(c, 10 - c, 3, (m - 1) // 2)
            for t in range(-lim, lim + 1):
                term = g[2 + p] * h[3 + t] * x[c + t] * np.conj(x[c - t])
                want[n] += (term * np.exp(-2j * np.pi * np.arange(m) * t / m)).real
    assert np.allclose(w, want, rtol=1e-12, atol=1e-12)


def test_smoothing_removes_the_cross_term_of_two_tones() -> None:
    # tones at 0.1 and 0.3 cycles per sample: their cross term sits at 0.2 (bin 64 of 160) and
    # turns once every 5 samples, so five equal time weights cancel it
    n = np.arange(160)
    x = np.exp(2j * np.pi * 0.1 * n) + np.exp(2j * np.pi * 0.3 * n)
    h = sf.window("hann", 31, symmetric=True)
    pseudo = sf.smoothed_pseudo_wigner_ville(x, h, [1.0])
    smooth = sf.smoothed_pseudo_wigner_ville(x, h, np.ones(5))
    assert abs(pseudo[80, 64]) > 0.5 * pseudo.max()
    assert abs(smooth[80, 64]) < 1e-2 * smooth.max()


def test_impulse_spreads_by_the_time_window() -> None:
    x = np.zeros(9)
    x[4] = 3.0
    g = np.array([0.5, 2.0, 1.0])
    w = sf.smoothed_pseudo_wigner_ville(x, [1.0, 0.25, 1.0], g)
    want = np.zeros((9, 9))
    want[3], want[4], want[5] = 2.25, 4.5, 1.125
    assert np.array_equal(w, want)


def test_real_input_has_real_type() -> None:
    w = sf.smoothed_pseudo_wigner_ville([1, 2, 3], [1], [1])
    assert w.dtype == np.float64
    assert w.shape == (3, 3)


@pytest.mark.parametrize(
    ("args", "start"),
    [
        (([], [1.0], [1.0]), "samples"),
        (([[1.0, 2.0]], [1.0], [1.0]), "samples"),
        (([1.0, np.nan], [1.0], [1.0]), "samples"),
        (([1.0, 2.0], [], [1.0]), "lag_window"),
        (([1.0, 2.0], [1.0, 1.0], [1.0]), "lag_window"),
        (([1.0, 2.0], [1j], [1.0]), "lag_window"),
        (([1.0, 2.0], [np.inf], [1.0]), "lag_window"),
        (([1.0, 2.0], [[1.0]], [1.0]), "lag_window"),
        (([1.0, 2.0], [1.0], []), "time_window"),
        (([1.0, 2.0], [1.0], [1.0, 2.0]), "time_window"),
        (([1.0, 2.0], [1.0], [1j]), "time_window"),
        (([1.0, 2.0], [1.0], [np.nan]), "time_window"),
        (([1.0, 2.0], [1.0], [[1.0]]), "time_window"),
        (([1.0, 2.0], [1.0], [1.0], 0), "nfft"),
        (([1.0, 2.0], [1.0], [1.0], 1.5), "nfft"),
        (([1.0, np.nan], [1.0, 1.0], [1.0, 1.0]), "samples"),
        (([1.0, 2.0], [1.0, 1.0], [1.0, 1.0]), "lag_window"),
        (([1.0, 2.0], [1.0], [1.0, 1.0], 0), "time_window"),
    ],
)
def test_bad_arguments(args: tuple[object, ...], start: str) -> None:
    with pytest.raises(ValueError, match=f"^{start}"):
        sf.smoothed_pseudo_wigner_ville(*args)  # type: ignore[arg-type]
