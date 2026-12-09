"""Wavelet denoising by the universal threshold (ADR 0744), decimated or stationary (ADR 0758),
in one and two dimensions (ADR 0763)."""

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
    assert r.noise == pytest.approx(KAPPA * 0.6 * big, rel=1e-15, abs=0)


def test_the_median_of_an_odd_count_is_the_middle_one() -> None:
    x = [0.0, 1.0, 0.0, 3.0, 0.0, 9.0]  # haar |d_1| = (1, 3, 9)/sqrt2
    assert sf.wavelet_denoise(x, "haar", 1).noise == KAPPA * (3 / math.sqrt(2))


def test_noise_past_the_doubles_shrinks_every_detail() -> None:
    big = np.finfo(float).max
    r = sf.wavelet_denoise([0.6 * big, -0.6 * big] * 4, "haar", 1)
    assert r.noise == math.inf and r.threshold == math.inf
    assert list(r.samples) == [0.0] * 8


@pytest.mark.parametrize("k", [-1054, -1050, -1040, -1000, 1000, 1020])
@pytest.mark.parametrize(("wavelet", "levels"), [("haar", 1), ("haar", 3), ("db2", 2)])
def test_a_power_of_two_scales_exactly(k: int, wavelet: str, levels: int) -> None:
    # computed on the samples scaled by a power of 2 (ADRs 0745, 0747), so 2^k times the samples
    # gives 2^k times the result, rounded once: decisions do not change in the subnormals or near
    # the top
    # multiples of 2^-20 below 2, so 2^k x is exact down to k = -1054
    x = np.round(NOISY / np.max(np.abs(NOISY)) * 1.5 * 2**20) / 2**20
    r = sf.wavelet_denoise(x, wavelet, levels)
    s = sf.wavelet_denoise(np.ldexp(x, k), wavelet, levels)
    np.testing.assert_array_equal(s.samples, np.ldexp(r.samples, k))
    assert s.noise == math.ldexp(r.noise, k) and s.threshold == math.ldexp(r.threshold, k)


def test_subnormal_details_are_not_rounded_before_the_median() -> None:
    # haar of (3, 1, 7, 5, 13, 1, 1, 3) ulps: d_1 = (2, 2, 12, -2)/sqrt2 = 1.41, 1.41, 8.49, -1.41
    # ulps; rounded to the subnormals each 1.41 is 1, and the halved median 1/2 + 1/2 is 0, so
    # nothing was shrunk; exactly, the noise is 2.10 ulps and lambda 4.28
    tiny = 5e-324
    x = np.array([3.0, 1.0, 7.0, 5.0, 13.0, 1.0, 1.0, 3.0])
    r = sf.wavelet_denoise(x * tiny, "haar", 1)
    assert r.noise == 2 * tiny and r.threshold == 4 * tiny
    want = np.ldexp(sf.wavelet_denoise(x, "haar", 1).samples, -1074)
    np.testing.assert_array_equal(r.samples, want)
    assert list(r.samples[:4] / tiny) == [2, 2, 6, 6]


def test_the_even_median_rounds_once() -> None:
    # |d_1| = (0, 1, 1, 1) ulps of the smallest subnormal beside a top of 1: (1 + 1)/2 is 1 ulp,
    # 1/2 + 1/2 would round each half to 0; the noise is kappa ulps, 1 ulp
    tiny = 5e-324
    r = sf.wavelet_denoise([1.0, 1.0, 0.0, tiny, 0.0, tiny, 0.0, tiny], "haar", 1)
    assert r.noise == tiny


def test_a_detail_past_the_doubles_with_a_given_threshold() -> None:
    # d_1 = sqrt2 BIG is past the doubles but shrunk by BIG it is not: the samples are
    # +-(sqrt2 - 1) BIG/sqrt2
    big = np.finfo(float).max
    r = sf.wavelet_denoise([big, -big], "haar", 1, threshold=big)
    w = (1 - 1 / math.sqrt(2)) * big
    np.testing.assert_allclose(r.samples, [w, -w], rtol=1e-15)
    assert r.noise == math.inf and r.threshold == big


def test_an_intermediate_approximation_past_the_doubles_is_not_refused() -> None:
    # dwt_multilevel refuses a_1 = 1.27 BIG; the denoiser works on the scaled samples
    big = 0.9 * np.finfo(float).max
    r = sf.wavelet_denoise([big] * 4, "haar", 2)
    np.testing.assert_allclose(r.samples, [big] * 4, rtol=1e-15)
    assert r.noise == 0 and r.threshold == 0


def test_a_negative_zero_threshold_is_reported_as_zero() -> None:
    r = sf.wavelet_denoise(NOISY, "haar", 2, threshold=-0.0)
    assert math.copysign(1, r.threshold) == 1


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
        (NOISY, "db11", 2),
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


SMALL = 1.3 * 2.0**-60  # 2^-1060 times a top near 2^1000: subnormal if scaled into [1, 2)
BIG = 1.7976931348623157e308


def test_a_small_sample_beside_a_huge_top_keeps_its_digits() -> None:
    # haar, one level, threshold 0 gives the samples back; scaled into [1, 2) the small one was
    # subnormal and came back 3.8e-5 off (review of ADR 0745)
    x = [2.0**1000, 2.0**1000, 0.0, SMALL]
    r = sf.wavelet_denoise(x, "haar", 1, threshold=0.0)
    np.testing.assert_allclose(r.samples, x, rtol=1e-15, atol=0)


@pytest.mark.parametrize(("factor", "kept"), [(0.97, True), (1.03, False)])
def test_a_small_detail_beside_a_huge_top_is_judged_exactly(factor: float, kept: bool) -> None:
    # the pair (0, y) has detail -y/sqrt2; just above the threshold it stays, just below it goes
    x = [2.0**1000, 2.0**1000, 0.0, SMALL]
    r = sf.wavelet_denoise(x, "haar", 1, threshold=factor * SMALL / math.sqrt(2), mode="hard")
    want = x if kept else [2.0**1000, 2.0**1000, SMALL / 2, SMALL / 2]
    np.testing.assert_allclose(r.samples, want, rtol=1e-15, atol=0)


def test_negative_samples_near_the_largest_double() -> None:
    # the scale is taken from the largest magnitude, not the largest value: 0.9 BIG at two
    # levels of haar is 1.8 BIG unscaled. All details 0: the samples come back
    x = [-0.9 * BIG] * 4
    r = sf.wavelet_denoise(x, "haar", 2)
    np.testing.assert_allclose(r.samples, x, rtol=1e-15, atol=0)
    assert r.noise == 0.0


def test_the_scale_is_not_taken_from_the_first_sample() -> None:
    x = [1.0, 0.9 * BIG, 0.9 * BIG, 0.9 * BIG]
    r = sf.wavelet_denoise(x, "haar", 2, threshold=0.0)
    np.testing.assert_allclose(r.samples, x, rtol=1e-15, atol=1e-15 * BIG)


def test_a_tiny_given_threshold_is_reported_as_given() -> None:
    # 3 times the smallest subnormal, beside a top near the largest double: scaled down and back
    # it would round to 0
    tiny = 3 * 5e-324
    r = sf.wavelet_denoise([0.9 * BIG, 0.0, 0.5, 0.25], "haar", 1, threshold=tiny)
    assert r.threshold == tiny


def test_six_levels_of_a_constant_near_the_largest_double() -> None:
    # a_6 = 8 times the samples: the scaled top needs room below the largest double (ADR 0747);
    # twelve rounded haar steps, six each way
    x = [-0.9 * BIG] * 64
    np.testing.assert_allclose(sf.wavelet_denoise(x, "haar", 6).samples, x, rtol=3e-15, atol=0)


def test_twenty_levels_of_a_constant_near_the_largest_double() -> None:
    # a_20 = 2^10 times the samples: fits below the largest double only with the top at 2^960
    # (a top at 2^1014 or above overflows); forty rounded haar steps (ADR 0749)
    x = np.full(2**20, -0.9 * BIG)
    np.testing.assert_allclose(sf.wavelet_denoise(x, "haar", 20).samples, x, rtol=1e-14, atol=0)


def test_a_sample_2_to_the_1981_below_the_top_keeps_its_digits() -> None:
    # scaled to a top in [2^960, 2^961), 1.3 2^-959 lands at 1.3 2^-1021, still normal; a top
    # scaled to 2^900 would make it subnormal (ADRs 0747, 0749)
    x = [2.0**1022, 2.0**1022, 0.0, 1.3 * 2.0**-959]
    r = sf.wavelet_denoise(x, "haar", 1, threshold=0.0)
    np.testing.assert_allclose(r.samples, x, rtol=1e-15, atol=0)


def test_a_given_threshold_past_the_doubles_when_scaled() -> None:
    # subnormal samples scale up by about 2^2000: a threshold of 1 scales past the doubles, is
    # taken as infinite and removes every detail, and is reported as given (ADR 0749)
    r = sf.wavelet_denoise([3e-320, 1e-320, 0.0, 2e-320], "haar", 1, threshold=1.0)
    np.testing.assert_array_equal(r.samples, [2e-320, 2e-320, 1e-320, 1e-320])
    assert r.threshold == 1.0


def test_the_scale_is_not_taken_without_the_last_sample() -> None:
    x = [1.0, 2.0, 0.0, 0.9 * BIG]
    r = sf.wavelet_denoise(x, "haar", 1, threshold=0.0)
    np.testing.assert_allclose(r.samples, x, rtol=1e-15, atol=0)


# Stationary (translation-invariant) denoising (ADR 0758)


@pytest.mark.parametrize("mode", ["soft", "hard"])
@pytest.mark.parametrize(("wavelet", "levels"), [("haar", 3), ("db2", 2), ("db6", 3)])
def test_stationary_is_cycle_spinning(wavelet: str, levels: int, mode: str) -> None:
    # Coifman and Donoho: the average over all 2^levels rotations of the decimated denoiser,
    # each rotated back, at one given threshold
    shifts = 1 << levels
    want = np.zeros(64)
    for k in range(shifts):
        r = sf.wavelet_denoise(np.roll(NOISY, k), wavelet, levels, threshold=0.15, mode=mode)
        want += np.roll(r.samples, -k) / shifts
    got = sf.wavelet_denoise(NOISY, wavelet, levels, threshold=0.15, mode=mode, stationary=True)
    np.testing.assert_allclose(got.samples, want, rtol=0, atol=1e-14)


@pytest.mark.parametrize("wavelet", ["haar", "db2", "db10"])
def test_stationary_is_shift_invariant(wavelet: str) -> None:
    # the decimated denoiser's result moves with an odd shift; the stationary one's exactly
    r = sf.wavelet_denoise(NOISY, wavelet, 2, stationary=True)
    s = sf.wavelet_denoise(np.roll(NOISY, 3), wavelet, 2, stationary=True)
    np.testing.assert_array_equal(s.samples, np.roll(r.samples, 3))
    assert s.noise == r.noise and s.threshold == r.threshold
    d = sf.wavelet_denoise(NOISY, wavelet, 2).samples
    e = sf.wavelet_denoise(np.roll(NOISY, 3), wavelet, 2).samples
    assert np.max(np.abs(e - np.roll(d, 3))) > 1e-3


def test_stationary_noise_and_threshold_from_every_finest_detail() -> None:
    _, d1 = sf.swt(NOISY, "db2", 1)
    noise = KAPPA * float(np.median(np.abs(d1)))
    r = sf.wavelet_denoise(NOISY, "db2", 1, stationary=True)
    assert r.noise == pytest.approx(noise, rel=1e-15, abs=0)
    assert r.threshold == pytest.approx(noise * math.sqrt(2 * math.log(64)), rel=1e-15, abs=0)
    a, d = sf.swt(NOISY, "db2", 1)
    want = sf.iswt([a, shrink(d, r.threshold, "soft")], "db2")
    np.testing.assert_allclose(r.samples, want, rtol=0, atol=1e-15)


def test_stationary_removes_more_noise_than_decimated() -> None:
    # averaging over the shifts removes the decimated denoiser's shift artifacts
    rng = np.random.default_rng(758)
    t = np.arange(256)
    clean = np.sin(2 * np.pi * t / 64) + np.where(t % 100 < 37, 1.0, 0.0)
    worse = 0
    for _ in range(10):
        x = clean + 0.2 * rng.standard_normal(256)
        e_dec = np.sum((sf.wavelet_denoise(x, "db4", 4).samples - clean) ** 2)
        e_sta = np.sum((sf.wavelet_denoise(x, "db4", 4, stationary=True).samples - clean) ** 2)
        worse += e_sta >= e_dec
    assert worse == 0


def test_stationary_follows_the_swt_rules() -> None:
    with pytest.raises(ValueError, match="divisible"):
        sf.wavelet_denoise([1.0, 2.0, 3.0, 4.0, 5.0, 6.0], "haar", 2, stationary=True)
    with pytest.raises(ValueError, match="mode"):
        sf.wavelet_denoise(NOISY, "haar", 2, mode="garrote", stationary=True)
    with pytest.raises(ValueError):
        sf.wavelet_denoise(NOISY, "db11", 2, stationary=True)


# Two-dimensional denoising (ADR 0763)

ROWS, COLS = np.mgrid[0:32, 0:32]
DISK = np.where((ROWS - 13) ** 2 + (COLS - 18) ** 2 < 60, 2.0, 0.0)
NOISY2 = DISK + 0.1 * np.random.default_rng(763).standard_normal((32, 32))


@pytest.mark.parametrize("stationary", [False, True])
@pytest.mark.parametrize(("wavelet", "mode"), [("haar", "soft"), ("db2", "hard"), ("db5", "soft")])
def test_2d_is_the_transform_shrunk_and_inverted(wavelet: str, mode: str, stationary: bool) -> None:
    r = sf.wavelet_denoise2(NOISY2, wavelet, 3, mode=mode, stationary=stationary)
    c = (sf.swt2 if stationary else sf.dwt2_multilevel)(NOISY2, wavelet, 3)
    assert r.noise == KAPPA * float(np.median(np.abs(c.diagonal[-1])))
    assert r.threshold == r.noise * math.sqrt(2 * math.log(32 * 32))
    hs, vs, ds = (
        [shrink(d, r.threshold, mode) for d in m] for m in (c.horizontal, c.vertical, c.diagonal)
    )
    inverse = sf.iswt2 if stationary else sf.idwt2_multilevel
    want = inverse(c.approximation, hs, vs, ds, wavelet)
    np.testing.assert_allclose(r.samples, want, rtol=0, atol=1e-15)


def test_2d_noise_is_taken_from_the_diagonal_only() -> None:
    # stripes along the rows put large values in one detail orientation and none in the diagonal
    x = np.tile(np.where(np.arange(16) % 2, 1.0, -1.0), (16, 1)) + 0.01 * np.eye(16)
    c = sf.dwt2_multilevel(x, "haar", 1)
    r = sf.wavelet_denoise2(x, "haar", 1)
    assert r.noise == KAPPA * float(np.median(np.abs(c.diagonal[0])))
    assert r.noise < 0.1 < float(np.median(np.abs(c.vertical[0])))


def test_2d_removes_most_of_the_noise() -> None:
    rng = np.random.default_rng(7630)
    clean = np.sin(ROWS / 5) + np.cos(COLS / 4)
    for _ in range(5):
        x = clean + 0.3 * rng.standard_normal((32, 32))
        before = np.sqrt(np.mean((x - clean) ** 2))
        for stationary in (False, True):
            r = sf.wavelet_denoise2(x, "db4", 3, stationary=stationary)
            assert np.sqrt(np.mean((r.samples - clean) ** 2)) < 0.8 * before
            assert 0.2 < r.noise < 0.4  # the noise was 0.3


@pytest.mark.parametrize("stationary", [False, True])
def test_2d_zero_and_huge_thresholds(stationary: bool) -> None:
    r = sf.wavelet_denoise2(NOISY2, "db3", 2, threshold=0.0, stationary=stationary)
    np.testing.assert_allclose(r.samples, NOISY2, rtol=0, atol=1e-14)
    assert r.threshold == 0.0
    r = sf.wavelet_denoise2(NOISY2, "haar", 2, threshold=1e6, stationary=stationary)
    c = (sf.swt2 if stationary else sf.dwt2_multilevel)(NOISY2, "haar", 2)
    zero = [np.zeros_like(d) for d in c.horizontal]
    inverse = sf.iswt2 if stationary else sf.idwt2_multilevel
    want = inverse(c.approximation, zero, zero, zero, "haar")
    np.testing.assert_allclose(r.samples, want, rtol=0, atol=1e-15)
    assert r.threshold == 1e6
    if not stationary:  # each 4 by 4 block its mean
        means = NOISY2.reshape(8, 4, 8, 4).mean(axis=(1, 3))
        np.testing.assert_allclose(r.samples, np.kron(means, np.ones((4, 4))), atol=1e-14)


@pytest.mark.parametrize(("wavelet", "levels"), [("haar", 2), ("db2", 2), ("db4", 3)])
def test_2d_stationary_is_cycle_spinning(wavelet: str, levels: int) -> None:
    # the average over all 4^levels shifts of rows and columns of the decimated denoiser
    k = 1 << levels
    x = NOISY2[:16, :16]
    want = np.zeros((16, 16))
    for i in range(k):
        for j in range(k):
            r = sf.wavelet_denoise2(np.roll(x, (i, j), (0, 1)), wavelet, levels, threshold=0.2)
            want += np.roll(r.samples, (-i, -j), (0, 1)) / (k * k)
    got = sf.wavelet_denoise2(x, wavelet, levels, threshold=0.2, stationary=True)
    np.testing.assert_allclose(got.samples, want, rtol=0, atol=1e-14)


@pytest.mark.parametrize("wavelet", ["haar", "db2", "db7"])
def test_2d_stationary_is_shift_invariant(wavelet: str) -> None:
    r = sf.wavelet_denoise2(NOISY2, wavelet, 2, stationary=True)
    s = sf.wavelet_denoise2(np.roll(NOISY2, (3, 5), (0, 1)), wavelet, 2, stationary=True)
    np.testing.assert_array_equal(s.samples, np.roll(r.samples, (3, 5), (0, 1)))
    assert s.noise == r.noise and s.threshold == r.threshold
    d = sf.wavelet_denoise2(NOISY2, wavelet, 2).samples
    e = sf.wavelet_denoise2(np.roll(NOISY2, (3, 5), (0, 1)), wavelet, 2).samples
    assert np.max(np.abs(e - np.roll(d, (3, 5), (0, 1)))) > 1e-3


@pytest.mark.parametrize("stationary", [False, True])
@pytest.mark.parametrize("k", [-1074, -600, 0, 600, 1000])
def test_2d_a_power_of_two_scales_exactly(k: int, stationary: bool) -> None:
    x = NOISY2[:8, :8] if k > -1074 else np.round(np.abs(NOISY2[:8, :8]) * 8)
    r = sf.wavelet_denoise2(x, "db2", 2, stationary=stationary)
    s = sf.wavelet_denoise2(np.ldexp(x, k), "db2", 2, stationary=stationary)
    np.testing.assert_array_equal(s.samples, np.ldexp(r.samples, k))
    assert s.noise == math.ldexp(r.noise, k) and s.threshold == math.ldexp(r.threshold, k)


@pytest.mark.parametrize("stationary", [False, True])
def test_2d_near_the_largest_double(stationary: bool) -> None:
    big = 1.7976931348623157e308
    for v in (0.9 * big, -0.9 * big):
        r = sf.wavelet_denoise2(np.full((16, 16), v), "haar", 4, stationary=stationary)
        np.testing.assert_allclose(r.samples, v, rtol=3e-15, atol=0)
        assert r.noise == 0.0 and r.threshold == 0.0
    checker = 0.6 * big * np.array([[1.0, -1.0], [-1.0, 1.0]])
    r = sf.wavelet_denoise2(np.tile(checker, (2, 2)), "haar", 1, stationary=stationary)
    assert r.noise == math.inf and r.threshold == math.inf
    np.testing.assert_array_equal(r.samples, 0.0)


def test_2d_a_negative_zero_threshold_is_reported_as_zero() -> None:
    r = sf.wavelet_denoise2(NOISY2, "haar", 1, threshold=-0.0)
    assert math.copysign(1.0, r.threshold) == 1.0


@pytest.mark.parametrize("stationary", [False, True])
def test_2d_rejects_bad_arguments(stationary: bool) -> None:
    def call(x: object = NOISY2, levels: int = 2, **kw: object) -> object:
        return sf.wavelet_denoise2(x, "haar", levels, stationary=stationary, **kw)  # type: ignore[arg-type]

    with pytest.raises(ValueError, match="mode"):
        call(mode="garrote")
    with pytest.raises(ValueError, match="mode"):
        call(mode=1)
    for bad in (-0.1, math.inf, math.nan, "0.1", True):
        with pytest.raises(ValueError):
            call(threshold=bad)
    with pytest.raises(ValueError, match="divisible"):
        call(NOISY2[:4, :6])
    with pytest.raises(ValueError, match="divisible"):
        call(NOISY2[:6, :8])
    for bad_levels in (0, -1, 1.0):
        with pytest.raises(ValueError):
            call(levels=bad_levels)  # type: ignore[arg-type]
    for x in ([], NOISY2[0], [[1.0, 2.0], [3.0]], [[1.0, math.nan], [3.0, 4.0]], NOISY2[None]):
        with pytest.raises(ValueError):
            call(x, levels=1)
    with pytest.raises(ValueError):
        sf.wavelet_denoise2(NOISY2, "db11", 1, stationary=stationary)
