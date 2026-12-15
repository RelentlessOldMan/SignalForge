"""Gammatone impulse response (conventions: Gammatone; ADR 0161)."""

from __future__ import annotations

import math
import warnings

import numpy as np
import pytest

import signalforge as sf


def test_unit_gain_at_center_and_order4_bandwidth() -> None:
    fs, fc, n = 16000.0, 2000.0, 2000
    h = sf.gammatone(fc, fs, n)
    nfft = 1 << 18
    mag = np.abs(np.fft.rfft(h, nfft))
    f = np.arange(mag.size) * fs / nfft
    gain = abs(np.sum(h * np.exp(-2j * np.pi * fc / fs * np.arange(n))))
    assert gain == pytest.approx(1.0, rel=1e-12, abs=0)
    above = f[mag >= 1 / math.sqrt(2)]
    want = 2 * math.sqrt(2**0.25 - 1) * 1.019 * float(sf.erb_bandwidth(fc))
    assert above[-1] - above[0] == pytest.approx(want, rel=0.02, abs=0)
    assert abs(f[np.argmax(mag)] - fc) < 0.05 * want


def test_one_tap_of_order_four_is_rejected() -> None:
    with pytest.raises(ValueError):
        sf.gammatone(1000.0, 16000.0, 1)


def test_any_scale() -> None:
    # ADR 0846: t^(N-1), t = n/fs, underflowed to 0 for a large fs, or overflowed for a small one
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        # at fs = 1e101 the 24.7 Hz in the ERB is 1e-99 of it, and (n/fs)^3 is still a double
        for fc, fs in ((3e307, 1e308), (1e119, 1e120)):
            h = sf.gammatone(fc, fs, 48)
            assert np.allclose(h, sf.gammatone(fc / fs * 1e101, 1e101, 48), rtol=1e-9, atol=1e-12)
        assert np.array_equal(sf.gammatone(3e-307, 1e-306, 48), -np.eye(48)[1])  # cos(0.6 pi) < 0
        h = sf.gammatone(1e119, 1e308, 6)
        assert np.allclose(h / h[1], [0, 1, 8, 27, 64, 125], rtol=1e-12, atol=0)
        assert np.array_equal(sf.gammatone(1e-300, 1e-299, 4), [0.0, 1.0, 0.0, 0.0])
