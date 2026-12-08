"""Wavelet denoising by the universal threshold (ADR 0744)."""

from __future__ import annotations

import math

import numpy as np
import pytest

import signalforge as sf

KAPPA = 1.4826022185056018
STEP = np.where(np.arange(64) < 24, 0.0, 2.0)  # the edge at a multiple of 8
NOISY = STEP + 0.1 * np.random.default_rng(744).standard_normal(64)


def shrink(c: np.ndarray, lam: float, mode: str) -> np.ndarray:
    keep = np.abs(c) > lam
    return np.where(keep, c - lam * np.sign(c) if mode == "soft" else c, 0.0)


@pytest.mark.parametrize("wavelet", ["haar", "db2"])
@pytest.mark.parametrize("mode", ["soft", "hard"])
def test_is_the_transform_shrunk_and_inverted(wavelet: str, mode: str) -> None:
    r = sf.wavelet_denoise(NOISY, wavelet, 3, mode=mode)
    c = sf.dwt_multilevel(NOISY, wavelet, 3)
    assert r.noise == KAPPA * float(np.median(np.abs(c[-1])))
    assert r.threshold == r.noise * math.sqrt(2 * math.log(64))
    want = sf.idwt_multilevel([c[0], *(shrink(d, r.threshold, mode) for d in c[1:])], wavelet)
    np.testing.assert_allclose(r.samples, want, rtol=0, atol=1e-15)


def test_removes_most_of_the_noise() -> None:
    # a step haar holds without a detail at its edge, up to 3 levels
    r = sf.wavelet_denoise(NOISY, "haar", 3)
    assert np.sqrt(np.mean((r.samples - STEP) ** 2)) < 0.5 * np.sqrt(np.mean((NOISY - STEP) ** 2))
    assert 0.07 < r.noise < 0.13  # the noise was 0.1


def test_a_given_threshold_is_used_and_the_noise_still_reported() -> None:
    r = sf.wavelet_denoise(NOISY, "db2", 2, threshold=0.25, mode="hard")
    assert r.threshold == 0.25
    assert r.noise == sf.wavelet_denoise(NOISY, "db2", 2).noise


def test_zero_threshold_gives_the_samples_back() -> None:
    r = sf.wavelet_denoise(NOISY, "db2", 3, threshold=0)
    np.testing.assert_allclose(r.samples, NOISY, rtol=0, atol=1e-14)


def test_a_huge_threshold_keeps_only_the_approximation() -> None:
    r = sf.wavelet_denoise(NOISY, "haar", 2, threshold=1e9)
    np.testing.assert_allclose(
        r.samples, np.repeat(NOISY.reshape(-1, 4).mean(axis=1), 4), atol=1e-14
    )


def test_soft_shrinks_survivors_and_hard_keeps_them() -> None:
    x = [0.0, 0.0, 0.0, 4.0]  # haar d_1 = (0, -4/sqrt2)
    soft = sf.wavelet_denoise(x, "haar", 1, threshold=1.0)
    hard = sf.wavelet_denoise(x, "haar", 1, threshold=1.0, mode="hard")
    np.testing.assert_allclose(hard.samples, x, atol=1e-15)
    s = 1 / math.sqrt(2)  # d = -4s + 1, a = 4s: x_2 = (a + d) s, x_3 = (a - d) s
    np.testing.assert_allclose(soft.samples, [0, 0, s, 4 - s], atol=1e-15)


def test_a_detail_at_the_threshold_is_zeroed() -> None:
    # |c| <= lambda is shrunk to 0: hard keeps nothing here, soft would give 0 anyway
    x = [0.0, 0.0, 0.0, 4.0]
    lam = float(abs(sf.dwt(x, "haar").detail[1]))
    r = sf.wavelet_denoise(x, "haar", 1, threshold=lam, mode="hard")
    np.testing.assert_allclose(r.samples, [0, 0, 2, 2], atol=1e-15)


def test_the_median_of_an_even_count_does_not_overflow() -> None:
    # two finest details of 0.6 BIG: their sum is past the doubles, their mean is not
    big = np.finfo(float).max
    u = 0.6 * big / math.sqrt(2)
    r = sf.wavelet_denoise([u, -u, -u, u], "haar", 1, threshold=0)
    assert r.noise == pytest.approx(KAPPA * 0.6 * big, rel=1e-15)


def test_the_median_of_an_odd_count_is_the_middle_one() -> None:
    x = [0.0, 1.0, 0.0, 3.0, 0.0, 9.0]  # haar |d_1| = (1, 3, 9)/sqrt2
    assert sf.wavelet_denoise(x, "haar", 1).noise == KAPPA * (3 / math.sqrt(2))


def test_noise_past_the_doubles_shrinks_every_detail() -> None:
    big = np.finfo(float).max
    r = sf.wavelet_denoise([0.6 * big, -0.6 * big] * 4, "haar", 1)
    assert r.noise == math.inf and r.threshold == math.inf
    assert list(r.samples) == [0.0] * 8


@pytest.mark.parametrize("mode", ["garrote", "Soft", None, 1])
def test_rejects_an_unknown_mode(mode: object) -> None:
    with pytest.raises(ValueError, match="mode"):
        sf.wavelet_denoise(NOISY, "haar", 2, mode=mode)  # type: ignore[arg-type]


@pytest.mark.parametrize("threshold", [-0.1, math.inf, math.nan, True, "1"])
def test_rejects_a_bad_threshold(threshold: object) -> None:
    with pytest.raises(ValueError, match="threshold"):
        sf.wavelet_denoise(NOISY, "haar", 2, threshold=threshold)  # type: ignore[arg-type]


@pytest.mark.parametrize(
    ("x", "wavelet", "levels"),
    [
        (NOISY, "db3", 2),
        (NOISY, "haar", 0),
        (NOISY[:12], "haar", 3),
        ([], "haar", 1),
        ([1.0, math.nan], "haar", 1),
        ([1j, 2.0], "haar", 1),
    ],
)
def test_rejects_what_dwt_multilevel_rejects(x: object, wavelet: str, levels: int) -> None:
    with pytest.raises(ValueError):
        sf.wavelet_denoise(x, wavelet, levels)  # type: ignore[arg-type]
