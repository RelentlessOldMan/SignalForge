"""A sample rate whose 1/(fs sum w^2), or 1/fs, leaves the doubles (ADR 0899, ADR 0900)."""

import math
from collections.abc import Callable

import numpy as np
import pytest
from numpy.typing import NDArray

import signalforge as sf

TINY, HUGE = 2.0**-1040, 2.0**1022
T = [2.0**-100, 2.0**-100, 0.0, 0.0]
H = [2.0**500, 2.0**500, 0.0, 0.0]


def test_welch_and_spectrogram() -> None:
    # the scale overflowed to inf (0 * inf, NaN, with a warning) or 4 fs to inf (a scale of 0)
    p = sf.welch_psd(T, TINY, nperseg=4, noverlap=0, window="rectangular").psd
    assert p.tolist() == pytest.approx([2.0**840, 2.0**840, 0.0], rel=1e-14, abs=0)
    p = sf.welch_psd(H, HUGE, nperseg=4, noverlap=0, window="rectangular").psd
    assert p.tolist() == pytest.approx([2.0**-22, 2.0**-22, 0.0], rel=1e-14, abs=0)
    s = sf.spectrogram(T, TINY, 4, noverlap=0, window="rectangular")
    assert s.psd[0].tolist() == pytest.approx([2.0**840, 2.0**840, 0.0], rel=1e-14, abs=0)
    assert s.times.tolist() == [math.inf]
    s = sf.spectrogram(H, HUGE, 4, noverlap=0, window="rectangular")
    assert s.psd[0].tolist() == pytest.approx([2.0**-22, 2.0**-22, 0.0], rel=1e-14, abs=0)


def test_cross_spectra() -> None:
    for x, fs, v in ((T, TINY, 2.0**840), (H, HUGE, 2.0**-22)):
        csd = sf.cross_spectral_density(x, x, fs, nperseg=4, noverlap=0, window="rectangular").csd
        np.testing.assert_allclose(csd, [v, v, 0.0], rtol=1e-14, atol=0)
        r = sf.coherent_output_power(x, x, fs, nperseg=4, noverlap=0, window="rectangular")
        assert r.coherent.tolist() == pytest.approx([v, v, 0.0], rel=1e-14, abs=0)
        assert r.noncoherent.tolist() == pytest.approx([0.0, 0.0, 0.0], rel=0, abs=1e-14 * v)


def test_subnormal_rate() -> None:
    # the smallest rate, 2^-1074: 1/(4 fs) = 2^1072, so |X|^2 = 2^-1100 [4, 2, 0] gives
    # [2^-26, 2^-26, 0]
    x = [2.0**-550, 2.0**-550, 0.0, 0.0]
    p = sf.welch_psd(x, 5e-324, nperseg=4, noverlap=0, window="rectangular").psd
    assert p.tolist() == pytest.approx([2.0**-26, 2.0**-26, 0.0], rel=1e-14, abs=0)


def test_estimators() -> None:
    # ADR 0900: each estimator divided the unit-scaled density by fs itself, +inf at a tiny rate
    # (with a warning from multitaper) and subnormal at a huge one; the PSD is proportional to
    # the samples squared over the rate, so scaling both by powers of 2 scales it exactly
    x = [math.sin(0.7 * i) + 0.3 * math.cos(2.1 * i) for i in range(16)]
    ests: list[Callable[[list[float], float], NDArray[np.float64]]] = [
        lambda s, fs: sf.multitaper_psd(s, fs, 2.0).psd,
        lambda s, fs: sf.multitaper_psd(s, fs, 2.0, adaptive=True).psd,
        lambda s, fs: sf.yule_walker_psd(s, fs, 3).psd,
        lambda s, fs: sf.burg_psd(s, fs, 3).psd,
        lambda s, fs: sf.blackman_tukey_psd(s, fs, 4).psd,
        lambda s, fs: sf.covariance_method_psd(s, fs, 3).psd,
    ]
    for est in ests:
        base = est(x, 3.0)
        for ks, kf in ((-540, -1060), (500, 1012)):
            got = est([math.ldexp(v, ks) for v in x], math.ldexp(3.0, kf))
            assert got.tolist() == pytest.approx(
                np.ldexp(base, 2 * ks - kf).tolist(), rel=1e-12, abs=0
            )
    base = sf.ar_psd([1.0, -0.6], 0.7, 3.0, 8).psd
    for ke, kf in ((-1000, -1060), (1000, 1012)):
        got = sf.ar_psd([1.0, -0.6], math.ldexp(0.7, ke), math.ldexp(3.0, kf), 8).psd
        assert got.tolist() == pytest.approx(np.ldexp(base, ke - kf).tolist(), rel=1e-12, abs=0)


def test_enbw_and_stft_times() -> None:
    # ADR 0901: enbw_bins * fs overflowed first; an STFT center past the doubles warned in Python
    fs = 3 * 2.0**1022
    r = sf.welch_psd([0.0] * 4, fs, nperseg=4, noverlap=0, window="hann")
    assert r.enbw_hz == 9 * 2.0**1019
    assert sf.spectrogram([0.0] * 4, fs, 4, noverlap=0, window="hann").enbw_hz == 9 * 2.0**1019
    s = sf.stft([1.0, 2.0, 3.0, 4.0], 2.0**-1040, 2, noverlap=0, window="rectangular")
    assert s.times.tolist() == [math.inf, math.inf]
