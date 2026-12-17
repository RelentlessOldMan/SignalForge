"""FM stereo pilot recovery and demultiplexing (conventions: Analog modulation; ADR 0937)."""

from __future__ import annotations

import math
from typing import Any

import numpy as np
import pytest

import signalforge as sf


def _nominal(n: int, fp: float, fs: float) -> Any:
    k = np.arange(n) * (math.fmod(fp, fs) / fs)
    return 2 * math.pi * (k - np.round(k))


def test_no_gains_is_the_nominal_phase() -> None:
    x = np.random.default_rng(3).uniform(-1, 1, 500)
    phase = sf.fm_stereo_pilot_phase(x, 19e3, 192e3, 0.0, 0.0)
    # pi and -pi are the same phase: compare the wrapped difference
    diff = np.angle(np.exp(1j * (phase - _nominal(500, 19e3, 192e3))))
    np.testing.assert_allclose(diff, 0, rtol=0, atol=1e-11)


def test_matches_the_loop() -> None:
    x = np.random.default_rng(4).uniform(-1, 1, 40)
    w0, phi, v, want = 2 * math.pi * 19e3 / 170e3, 0.0, 0.0, []
    for s in x:
        want.append(phi)
        e = s * math.cos(phi)
        v += 0.03 * e
        phi += w0 + 0.2 * e + v
        phi -= math.tau * round(phi / math.tau)
    np.testing.assert_allclose(
        sf.fm_stereo_pilot_phase(x, 19e3, 170e3, 0.2, 0.03), want, atol=1e-14
    )


def test_pilot_is_reduced_by_the_rate() -> None:
    # fp/fs would lose the pilot's fraction at 2^30 rates up; fmod(fp, fs) is exact
    x = np.random.default_rng(2).uniform(-1, 1, 200)
    a = sf.fm_stereo_pilot_phase(x, 192e3 * 2**30 + 19e3, 192e3, 0.01, 1e-4)
    np.testing.assert_array_equal(a, sf.fm_stereo_pilot_phase(x, 19e3, 192e3, 0.01, 1e-4))


@pytest.mark.parametrize(("offset", "drift"), [(0.5, 0.0), (-2.0, 0.0), (2.5, 20.0)])
def test_locks_to_the_pilot(offset: float, drift: float) -> None:
    # a pilot of amplitude a has detector slope a/2; the double-frequency term leaves a ripple
    fs, fp, n = 192e3, 19e3, 20000
    theta = 2 * math.pi * (fp + drift) / fs * np.arange(n) + offset
    phase = sf.fm_stereo_pilot_phase(0.5 * np.sin(theta), fp, fs, 0.02, 4e-5)
    err = np.angle(np.exp(1j * (theta - phase)))
    assert np.max(np.abs(err[-2000:])) < 0.02
    assert abs(np.mean(err[-2000:])) < 5e-3


def test_without_ki_a_frequency_offset_leaves_a_phase_error() -> None:
    # the loop's frequency word is then kp e alone, so e settles at dw/kp and the phase error
    # at asin(2 dw/(kp a)) to first order (4e-3 off here)
    fs, fp, n, a, kp = 192e3, 19e3, 20000, 0.5, 0.05
    dw = 2 * math.pi * 30 / fs
    theta = 2 * math.pi * (fp + 30) / fs * np.arange(n)
    phase = sf.fm_stereo_pilot_phase(a * np.sin(theta), fp, fs, kp, 0.0)
    err = np.angle(np.exp(1j * (theta - phase)))
    assert abs(np.mean(err[-4000:]) - math.asin(2 * dw / (kp * a))) < 1e-2


def test_round_trip_through_the_loop() -> None:
    # a 19 kHz pilot found by the loop, then a 63-tap low-pass at 15 kHz, gives the channels
    # back to within the leak of audio into the loop
    fs, fp, p, n = 192e3, 19e3, 0.1, 30000
    t = np.arange(n) / fs
    left, right = 0.6 * np.sin(2 * math.pi * 1000 * t), 0.4 * np.sin(2 * math.pi * 400 * t)
    c = sf.fm_stereo_composite(left, right, fp, fs, p)
    c = np.concatenate((np.zeros(37), c))[:n]  # the pilot starts 37 samples late: an unknown phase
    taps = sf.fir_lowpass(127, 15e3, fs)
    phase = sf.fm_stereo_pilot_phase(c, fp, fs, 0.02, 4e-5)
    out = sf.fm_stereo_demultiplex(c, phase, p, taps)
    lag = 37 + 63
    np.testing.assert_allclose(out.left[-5000:], left[-5000 - lag : -lag], rtol=0, atol=0.01)
    np.testing.assert_allclose(out.right[-5000:], right[-5000 - lag : -lag], rtol=0, atol=0.01)


def test_demultiplex_with_the_composite_phase_is_decode() -> None:
    c = np.random.default_rng(6).uniform(-1, 1, 60)
    taps = [0.1, 0.2, 0.4, 0.2, 0.1]
    a = sf.fm_stereo_demultiplex(c, _nominal(60, 19e3, 180e3), 0.08, taps)
    b = sf.fm_stereo_decode(c, 19e3, 180e3, 0.08, taps)
    np.testing.assert_array_equal(a.left, b.left)
    np.testing.assert_array_equal(a.right, b.right)


def test_empty() -> None:
    assert sf.fm_stereo_pilot_phase([], 19e3, 152e3, 0.1, 0.01).size == 0
    out = sf.fm_stereo_demultiplex([], [], 0.1, [1.0])
    assert out.left.size == 0
    assert out.right.size == 0


@pytest.mark.parametrize(
    ("kw", "match"),
    [
        ({"signal": [0.1, math.nan]}, "signal"),
        ({"signal": [[0.1]]}, "signal"),
        ({"kp": -0.1}, "kp"),
        ({"ki": math.nan}, "ki"),
        ({"ki": -1e-5}, "ki"),
        ({"sample_rate": 0.0}, "sample_rate"),
        ({"pilot_frequency": math.inf}, "pilot_frequency"),
        ({"signal": [1e308], "kp": 2.0, "ki": 0.0}, "past the doubles"),
        ({"signal": [1e308], "kp": 0.0, "ki": 2.0}, "past the doubles"),
    ],
)
def test_phase_rejects(kw: dict[str, Any], match: str) -> None:
    args: dict[str, Any] = {
        "signal": [0.1, 0.2],
        "pilot_frequency": 19e3,
        "sample_rate": 152e3,
        "kp": 0.1,
        "ki": 0.01,
    }
    with pytest.raises(ValueError, match=match):
        sf.fm_stereo_pilot_phase(**{**args, **kw})


@pytest.mark.parametrize(
    ("kw", "match"),
    [
        ({"composite": [0.1, math.nan]}, "composite"),
        ({"phase": [0.0, math.inf]}, "phase"),
        ({"phase": [0.0]}, "as long as"),
        ({"pilot_level": 1.0}, "pilot_level"),
        ({"pilot_level": -0.1}, "pilot_level"),
        ({"taps": []}, "taps"),
        ({"taps": [0.5, math.nan]}, "taps"),
        ({"composite": [6e307], "phase": [math.pi / 4], "pilot_level": 0.0}, "left"),
        ({"composite": [6e307], "phase": [-math.pi / 4], "pilot_level": 0.0}, "right"),
    ],
)
def test_demultiplex_rejects(kw: dict[str, Any], match: str) -> None:
    args: dict[str, Any] = {
        "composite": [0.1, 0.2],
        "phase": [0.0, 0.5],
        "pilot_level": 0.1,
        "taps": [1.0],
    }
    with pytest.raises(ValueError, match=match):
        sf.fm_stereo_demultiplex(**{**args, **kw})
