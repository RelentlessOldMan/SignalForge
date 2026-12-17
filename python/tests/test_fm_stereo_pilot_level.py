"""FM stereo pilot level, a lock detector (conventions: Analog modulation; ADR 0939)."""

from __future__ import annotations

import math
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
    ("kw", "match"),
    [
        ({"smoothing": 0.0}, "smoothing"),
        ({"smoothing": 1.5}, "smoothing"),
        ({"smoothing": math.nan}, "smoothing"),
        ({"signal": [0.1, math.nan]}, "signal"),
        ({"phase": [0.0, math.inf]}, "phase"),
        ({"phase": [0.0]}, "phase"),
        ({"signal": [1e308, 0.0], "phase": [math.pi / 2, 0.0]}, "doubles"),
        (
            {"signal": [8e307, -8e307], "phase": [math.pi / 2] * 2, "smoothing": 1.0},
            "doubles",
        ),
    ],
)
def test_rejects(kw: dict[str, Any], match: str) -> None:
    args: dict[str, Any] = {"signal": [0.1, 0.2], "phase": [0.0, 1.0], "smoothing": 0.1}
    with pytest.raises(ValueError, match=match):
        sf.fm_stereo_pilot_level(**{**args, **kw})
