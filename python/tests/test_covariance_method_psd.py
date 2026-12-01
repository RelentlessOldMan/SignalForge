"""Covariance-method AR PSD (conventions: covariance-method AR PSD; ADR 0680)."""

from __future__ import annotations

import numpy as np
import pytest

import signalforge as sf


def _fit(x: np.ndarray, p: int, modified: bool) -> tuple[np.ndarray, float]:
    """Least squares by the normal equations, independent of the QR in the library."""
    n = x.size
    y = np.array([[x[k - j] for j in range(1, p + 1)] for k in range(p, n)])
    t = -x[p:]
    if modified:
        yb = np.array([[np.conj(x[k - p + j]) for j in range(1, p + 1)] for k in range(p, n)])
        y, t = np.vstack([y, yb]), np.concatenate([t, -np.conj(x[: n - p])])
    a = np.linalg.solve(y.conj().T @ y, y.conj().T @ t)
    r = y @ a - t
    return np.concatenate([[1.0], a]), float(np.sum(np.abs(r) ** 2)) / len(t)


@pytest.mark.parametrize("modified", [False, True])
@pytest.mark.parametrize("cx", [False, True])
def test_matches_the_normal_equations(modified: bool, cx: bool) -> None:
    rng = np.random.default_rng(1)
    for _ in range(100):
        p = int(rng.integers(1, 6))
        n = int(rng.integers(2 * p + 1, 40))
        x = rng.standard_normal(n) + (1j * rng.standard_normal(n) if cx else 0)
        a, s2 = _fit(x, p, modified)
        m = int(rng.integers(p + 1, 70))
        d = sf.covariance_method_psd(x, 3.0, p, modified=modified, nfft=m, one_sided=False)
        two = s2 / (3.0 * np.abs(np.fft.fft(a, m)) ** 2)
        np.testing.assert_allclose(d.psd, np.fft.fftshift(two), rtol=1e-8)


def test_order_one_modified_has_burgs_coefficient() -> None:
    rng = np.random.default_rng(2)
    for _ in range(50):
        x = rng.standard_normal(int(rng.integers(3, 30)))
        # the same a1 as Burg's k1, so the same shape; sigma^2 is normalized differently
        a = sf.covariance_method_psd(x, 1.0, 1, modified=True).psd
        b = sf.burg_psd(x, 1.0, 1).psd
        np.testing.assert_allclose(a / a[0], b / b[0], rtol=1e-10)


def test_resolves_two_close_tones() -> None:
    n = np.arange(64)
    rng = np.random.default_rng(3)
    x = np.cos(2 * np.pi * 0.20 * n) + np.cos(2 * np.pi * 0.23 * n) + 0.01 * rng.standard_normal(64)
    d = sf.covariance_method_psd(x, 1.0, 12, modified=True, nfft=2000)
    f, p = d.frequencies, d.psd
    band = (f > 0.15) & (f < 0.28)
    peaks = [i for i in np.flatnonzero(band) if p[i] > p[i - 1] and p[i] > p[i + 1]]
    assert len(peaks) == 2
    assert abs(float(f[peaks[0]]) - 0.20) < 0.005 and abs(float(f[peaks[1]]) - 0.23) < 0.005


@pytest.mark.parametrize("k", [1, -1, 500, -540])
@pytest.mark.parametrize("modified", [False, True])
def test_scales_with_the_square_of_the_samples(k: int, modified: bool) -> None:
    rng = np.random.default_rng(4)
    x = rng.standard_normal(20) + 1j * rng.standard_normal(20)
    a = sf.covariance_method_psd(x, 1.0, 4, modified=modified).psd
    b = sf.covariance_method_psd(
        np.ldexp(x.real, k) + 1j * np.ldexp(x.imag, k), 1.0, 4, modified=modified
    ).psd
    np.testing.assert_array_equal(b, np.ldexp(a, 2 * k))


def test_real_samples_give_an_even_two_sided_density() -> None:
    x = np.random.default_rng(5).standard_normal(30)
    d = sf.covariance_method_psd(x, 1.0, 5, one_sided=False, nfft=32)
    np.testing.assert_allclose(d.psd[1:], d.psd[1:][::-1], rtol=1e-12)


def test_fuzz_never_gives_nan() -> None:
    rng = np.random.default_rng(6)
    for _ in range(2000):
        n = int(rng.integers(2, 12))
        x = np.where(
            rng.random(n) < 0.3, 0.0, np.ldexp(rng.standard_normal(n), rng.integers(-500, 500, n))
        )
        try:
            d = sf.covariance_method_psd(
                x, 1.0, int(rng.integers(1, n)), modified=bool(rng.random() < 0.5)
            )
        except ValueError:
            continue
        assert np.all(d.psd >= 0)


def test_exactly_order_errors_is_rejected() -> None:
    rng = np.random.default_rng(7)
    for p in range(1, 6):
        with pytest.raises(ValueError, match="more prediction errors than order"):
            sf.covariance_method_psd(rng.standard_normal(2 * p), 1.0, p)
        n = p + (p + 1) // 2  # 2(N - p) is p or p + 1
        if 2 * (n - p) == p:
            with pytest.raises(ValueError, match="more prediction errors than order"):
                sf.covariance_method_psd(rng.standard_normal(n), 1.0, p, modified=True)


def test_an_all_zero_column_is_rank_deficient() -> None:
    with pytest.raises(ValueError, match="rank below order"):
        sf.covariance_method_psd([1.0, 0.0, 0.0, 0.0, 0.0], 1.0, 2)
    with pytest.raises(ValueError, match="rank below order"):
        sf.covariance_method_psd([1.0, 0.0, 0.0, 0.0], 1.0, 2, modified=True)
