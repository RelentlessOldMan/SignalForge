"""A sample rate whose 1/(fs sum w^2) leaves the doubles (ADR 0899)."""

import math

import numpy as np
import pytest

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
