"""A linear frequency drift (conventions: Channel, Frequency drift; ADR 0930)."""

from __future__ import annotations

import math
from typing import Any

import numpy as np
import pytest

import signalforge as sf


def test_no_drift_is_the_frequency_offset() -> None:
    x = np.exp(0.3j * np.arange(50)) * (1 + 0.1 * np.arange(50))
    np.testing.assert_allclose(
        sf.frequency_drift(x, 1234.5, 0.0, 8000.0, phase=0.2),
        sf.frequency_offset(x, 1234.5, 8000.0, 0.2),
        rtol=0,
        atol=1e-12,
    )


def test_instantaneous_frequency_ramps() -> None:
    fs, f0, rate = 48000.0, 1000.0, 2.0e5
    y = sf.frequency_drift(np.ones(400), f0, rate, fs)
    step = np.angle(y[1:] * np.conj(y[:-1])) / (2 * math.pi) * fs
    n = np.arange(399)
    np.testing.assert_allclose(step, f0 + rate * (n + 0.5) / fs, rtol=0, atol=1e-7)


def test_long_record_stays_exact() -> None:
    # h = 1/8: the angle is n^2 eighths of a cycle, however large n^2 gets
    n = np.arange(99990, 100000)
    y = sf.frequency_drift(np.ones(100000), 0.0, 4.0, 4.0)[n]
    np.testing.assert_allclose(y, np.exp(2j * math.pi * ((n * n) % 8) / 8), rtol=0, atol=1e-15)


def test_large_rate_keeps_its_fraction() -> None:
    # h = 2^30 + 1/8: unreduced, h n^2 passes 2^53 and loses the eighth
    n = np.arange(99990, 100000)
    y = sf.frequency_drift(np.ones(100000), 0.0, 2.0**35 + 4, 4.0)[n]
    np.testing.assert_allclose(y, np.exp(2j * math.pi * ((n * n) % 8) / 8), rtol=0, atol=1e-15)


def test_huge_rate_reduces() -> None:
    # 2^60 Hz/s at fs = 1 gives h = fmod(2^59, 1) = 0: no drift at all
    y = sf.frequency_drift(np.ones(6), 0.0, 2.0**60, 1.0)
    np.testing.assert_array_equal(y, np.ones(6))


def test_magnitude_kept() -> None:
    x = np.array([3 - 4j, 0.5j, -2.0])
    np.testing.assert_allclose(np.abs(sf.frequency_drift(x, 7.0, -3.0, 10.0)), np.abs(x))


@pytest.mark.parametrize(
    ("kw", "match"),
    [
        ({"offset_hz": math.nan}, "offset_hz"),
        ({"rate_hz_per_s": math.inf}, "rate_hz_per_s"),
        ({"rate_hz_per_s": 1e300, "sample_rate": 1e-10}, "rate_hz_per_s"),
        ({"sample_rate": 0.0}, "sample_rate"),
        ({"sample_rate": math.inf}, "sample_rate"),
        ({"phase": math.nan}, "phase"),
        ({"samples": [[1, 2]]}, "samples"),
    ],
)
def test_rejects(kw: dict[str, Any], match: str) -> None:
    args: dict[str, Any] = {"samples": [1, 1j], "offset_hz": 1.0, "rate_hz_per_s": 1.0}
    with pytest.raises(ValueError, match=match):
        sf.frequency_drift(**{**args, "sample_rate": 8.0, **kw})


def test_phase_is_exact_far_into_the_samples() -> None:
    # ADR 0945: nu n + h n^2 is reduced to its fraction exactly (here against exact fractions of
    # the doubles nu = 0.123 and h = 0.3); h n^2 rounded first was off by 7e-5 rad at n = 1e6
    from fractions import Fraction

    y = sf.frequency_drift(np.ones(2**20), 0.123, 0.6, 1.0)
    for n in (123457, 999999, 2**20 - 1):
        c = Fraction(0.123) * n + Fraction(0.3) * n * n
        want = np.exp(2j * math.pi * float(c - round(c)))
        assert abs(y[n] - want) < 1e-12, (n, y[n], want)
