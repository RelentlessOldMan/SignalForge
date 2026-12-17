"""FM stereo pilot level, a lock detector (conventions: Analog modulation; ADR 0939)."""

from __future__ import annotations

import math
import sys
from typing import Any

import numpy as np
import pytest

import signalforge as sf

FS, FP = 192e3, 19e3


def test_matches_the_recursion() -> None:
    rng = np.random.default_rng(1)
    x, ph = rng.uniform(-1, 1, 50), rng.uniform(-math.pi, math.pi, 50)
    got = sf.fm_stereo_pilot_level(x, ph, 0.1)
    y = 0.0
    for n in range(50):
        y += 0.1 * (2.0 * x[n] * math.sin(ph[n]) - y)
        assert got[n] == pytest.approx(y, rel=1e-14, abs=1e-16)


def test_locked_loop_reads_the_pilot_level() -> None:
    # composite pilot p = 0.1 under 0.9 of audio; the level settles at p cos(theta - phi)
    n = 40000
    t = np.arange(n) / FS
    left, right = 0.6 * np.sin(2 * np.pi * 1000 * t), 0.3 * np.sin(2 * np.pi * 400 * t)
    c = sf.fm_stereo_composite(left, right, FP, FS, 0.1)
    phase = sf.fm_stereo_pilot_phase(c, FP, FS, 0.02, 4e-5)
    level = sf.fm_stereo_pilot_level(c, phase, 1e-3)
    assert abs(level[-5000:].mean() - 0.1) < 2e-3


def test_no_pilot_reads_about_zero() -> None:
    n = 40000
    t = np.arange(n) / FS
    left, right = 0.6 * np.sin(2 * np.pi * 1000 * t), 0.3 * np.sin(2 * np.pi * 400 * t)
    c = sf.fm_stereo_composite(left, right, FP, FS, 0.0)
    phase = sf.fm_stereo_pilot_phase(c, FP, FS, 0.02, 4e-5)
    level = sf.fm_stereo_pilot_level(c, phase, 1e-3)
    assert np.abs(level[-5000:]).max() < 0.02


def test_quadrature_reads_zero() -> None:
    # a phase a quarter turn off the pilot: the mean of z is a cos(pi/2) = 0
    th = 2 * np.pi * FP / FS * np.arange(20000)
    level = sf.fm_stereo_pilot_level(0.5 * np.sin(th), th + np.pi / 2, 1e-3)
    assert abs(level[-1]) < 1e-3


def test_empty() -> None:
    assert sf.fm_stereo_pilot_level([], [], 0.5).size == 0


@pytest.mark.parametrize(
    ("s", "want"), [(1.0, [1.6e308, -1.6e308]), (0.5, [0.8e308, -0.4e308]), (0.25, [4e307, -1e307])]
)
def test_level_between_opposite_extremes(s: float, want: list[float]) -> None:
    # by hand: z = 1.6e308 then -1.6e308; y = s z, then y + s (z - y) lies between y and z though
    # z - y is past the doubles (ADR 0946)
    got = sf.fm_stereo_pilot_level([8e307, -8e307], [math.pi / 2] * 2, s)
    np.testing.assert_allclose(got, want, rtol=1e-15)


def test_level_rounding_past_the_top() -> None:
    # by hand at smoothing 1: y = z each sample, so the level goes to 2 (MAX/2) = MAX exactly,
    # though the halves round to just past it (ADR 0949)
    m = sys.float_info.max
    got = sf.fm_stereo_pilot_level([-8.436536739252796e306, m / 2], [math.pi / 2] * 2, 1.0)
    assert got.tolist() == [-1.6873073478505592e307, m]
    got = sf.fm_stereo_pilot_level([8.436536739252796e306, -m / 2], [math.pi / 2] * 2, 1.0)
    assert got.tolist() == [1.6873073478505592e307, -m]


def test_level_back_to_zero_exactly() -> None:
    # by hand at smoothing 1/2: z = 1.5 2^1023 twice gives y = 0.75 2^1023 and 1.125 2^1023, then
    # z = -1.125 2^1023 and z - y = -1.125 2^1024 overflows; the halves give y = 0 exactly
    a = 2.0**1022
    got = sf.fm_stereo_pilot_level([1.5 * a, 1.5 * a, -1.125 * a], [math.pi / 2] * 3, 0.5)
    assert got.tolist() == [1.5 * a, 2.25 * a, 0.0]


@pytest.mark.parametrize(
    ("kw", "match"),
    [
        ({"smoothing": 0.0}, "smoothing"),
        ({"smoothing": 1.5}, "smoothing"),
        ({"smoothing": math.nan}, "smoothing"),
        ({"signal": [0.1, math.nan]}, "signal"),
        ({"phase": [0.0, math.inf]}, "phase"),
        ({"phase": [0.0]}, "phase"),
        ({"signal": [1e308, 0.0], "phase": [math.pi / 2, 0.0]}, "doubles"),
    ],
)
def test_rejects(kw: dict[str, Any], match: str) -> None:
    args: dict[str, Any] = {"signal": [0.1, 0.2], "phase": [0.0, 1.0], "smoothing": 0.1}
    with pytest.raises(ValueError, match=match):
        sf.fm_stereo_pilot_level(**{**args, **kw})
