"""FM stereo decoding (conventions: Analog modulation; ADR 0936)."""

from __future__ import annotations

import math
from typing import Any

import numpy as np
import pytest

import signalforge as sf

AVG = [0.125] * 8


@pytest.mark.parametrize(
    ("left", "right", "p"), [(0.7, -0.2, 0.1), (-1.0, 1.0, 0.0), (0.3, 0.3, 0.5)]
)
def test_constant_channels_come_back(left: float, right: float, p: float) -> None:
    # the moving average over a whole pilot cycle at fs/8 takes out every sine and halves
    # sin^2 2 theta, so from sample 7 on the channels are exact
    c = sf.fm_stereo_composite(np.full(30, left), np.full(30, right), 19e3, 152e3, p)
    out = sf.fm_stereo_decode(c, 19e3, 152e3, p, AVG)
    np.testing.assert_allclose(out.left[7:], left, rtol=0, atol=1e-15)
    np.testing.assert_allclose(out.right[7:], right, rtol=0, atol=1e-15)


def test_matches_the_formula() -> None:
    rng = np.random.default_rng(5)
    c, h = rng.uniform(-1, 1, 50), rng.uniform(-0.5, 0.5, 6)
    fp, fs, p = 19e3, 200e3, 0.08
    k = np.arange(50) * (fp / fs)
    s2 = np.sin(4 * math.pi * (k - np.round(k)))
    m, d = np.convolve(h, c)[:50], np.convolve(h, c * s2)[:50]
    out = sf.fm_stereo_decode(c, fp, fs, p, h)
    np.testing.assert_allclose(out.left, (m + 2 * d) / (1 - p), rtol=1e-12, atol=1e-15)
    np.testing.assert_allclose(out.right, (m - 2 * d) / (1 - p), rtol=1e-12, atol=1e-15)


def test_linear_in_the_composite() -> None:
    rng = np.random.default_rng(8)
    a, b = rng.uniform(-1, 1, 30), rng.uniform(-1, 1, 30)
    args = (19e3, 170e3, 0.1, [0.2, 0.3, 0.5])
    one, two, both = (sf.fm_stereo_decode(x, *args) for x in (a, b, a + b))
    np.testing.assert_allclose(both.left, one.left + two.left, rtol=0, atol=1e-14)
    np.testing.assert_allclose(both.right, one.right + two.right, rtol=0, atol=1e-14)


def test_pilot_is_reduced_by_the_rate() -> None:
    # fp/fs would lose the pilot's fraction at 2^30 rates up; fmod(fp, fs) is exact
    c = np.random.default_rng(2).uniform(-1, 1, 40)
    a = sf.fm_stereo_decode(c, 192e3 * 2**30 + 19e3, 192e3, 0.1, [0.4, 0.6])
    b = sf.fm_stereo_decode(c, 19e3, 192e3, 0.1, [0.4, 0.6])
    np.testing.assert_array_equal(a.left, b.left)
    np.testing.assert_array_equal(a.right, b.right)


def test_empty() -> None:
    out = sf.fm_stereo_decode([], 19e3, 152e3, 0.1, AVG)
    assert out.left.size == 0
    assert out.right.size == 0


@pytest.mark.parametrize(
    ("kw", "match"),
    [
        ({"composite": [0.1, math.nan]}, "composite"),
        ({"composite": [[0.1]]}, "composite"),
        ({"pilot_level": 1.0}, "pilot_level"),
        ({"pilot_level": -0.1}, "pilot_level"),
        ({"sample_rate": 0.0}, "sample_rate"),
        ({"pilot_frequency": math.inf}, "pilot_frequency"),
        ({"taps": []}, "taps"),
        ({"taps": [0.5, math.nan]}, "taps"),
        ({"composite": [1e308], "pilot_level": 0.5, "taps": [1.0]}, "past the doubles"),
        ({"composite": [0, 6e307], "pilot_level": 0.0, "taps": [1.0]}, "left"),
        ({"composite": [0, 0, 0, 6e307], "pilot_level": 0.0, "taps": [1.0]}, "right"),
    ],
)
def test_rejects(kw: dict[str, Any], match: str) -> None:
    args: dict[str, Any] = {
        "composite": [0.1, 0.2],
        "pilot_frequency": 19e3,
        "sample_rate": 152e3,
        "pilot_level": 0.1,
        "taps": [0.5, 0.5],
    }
    with pytest.raises(ValueError, match=match):
        sf.fm_stereo_decode(**{**args, **kw})
