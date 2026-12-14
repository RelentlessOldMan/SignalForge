"""ERB scale (conventions: ERB scale; ADR 0160)."""

from __future__ import annotations

import math

import numpy as np
import pytest

import signalforge as sf


def test_round_trip() -> None:
    f = np.linspace(0.0, 20000.0, 41)
    assert sf.erb_rate_to_hz(sf.hz_to_erb_rate(f)) == pytest.approx(f, abs=1e-9)


def test_rate_slope_times_bandwidth_is_the_constant_ratio() -> None:
    f, h = np.array([100.0, 1000.0, 5000.0]), 1e-3
    slope = (np.asarray(sf.hz_to_erb_rate(f + h)) - np.asarray(sf.hz_to_erb_rate(f - h))) / (2 * h)
    ratio = 21.4 * 24.7 * 4.37 / (1000 * math.log(10))  # about 1.0032 (ADR 0160)
    assert slope * np.asarray(sf.erb_bandwidth(f)) == pytest.approx(ratio, rel=1e-7, abs=0)


def test_values_near_0_keep_their_digits() -> None:
    # ADR 0831: log10(1 + x) and 10^x - 1 kept 3 of a tiny x's digits; for the inverse the series
    # takes its second term, x^2/2, the third being 2e-23 of the first
    f, e = 1e-10, 1e-10
    want = 21.4 * 4.37e-3 * f / math.log(10)
    assert float(sf.hz_to_erb_rate(f)) == pytest.approx(want, rel=1e-12, abs=0)
    x = e * math.log(10) / 21.4
    want = (x + x * x / 2) * 1000 / 4.37
    assert float(sf.erb_rate_to_hz(e)) == pytest.approx(want, rel=1e-12, abs=0)


def test_values_near_the_largest_double_stay_finite() -> None:
    # ADR 0831: 4.37 f, and the inverse's value times 1000, passed the doubles
    f = 1e308
    want = 21.4 * (math.log10(4.37e-3) + 308)
    assert float(sf.hz_to_erb_rate(f)) == pytest.approx(want, rel=1e-14, abs=0)
    assert float(sf.erb_bandwidth(f)) == pytest.approx(24.7 * 4.37e-3 * f, rel=1e-14, abs=0)
    want = 10 ** (6540 / 21.4 - 305) * 1e305 / 4.37 * 1000
    assert float(sf.erb_rate_to_hz(6540.0)) == pytest.approx(want, rel=1e-12, abs=0)
