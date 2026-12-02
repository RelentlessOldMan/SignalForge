"""Notch and peak filters (ADR 0698)."""

from __future__ import annotations

import math

import numpy as np
import pytest

import signalforge as sf


def test_quarter_rate_with_q_one_half() -> None:
    # w0 = pi/2 and q = 1/2: c = 0 and alpha = 1, so a = [2, 0, 0] / 2
    notch = sf.notch_filter(0.25, 0.5, 1.0)
    peak = sf.peak_filter(0.25, 0.5, 1.0)
    np.testing.assert_allclose(notch, [[0.5, 0.0, 0.5, 1.0, 0.0, 0.0]], rtol=0, atol=1e-16)
    np.testing.assert_allclose(peak, [[0.5, 0.0, -0.5, 1.0, 0.0, 0.0]], rtol=0, atol=1e-16)


@pytest.mark.parametrize(("f", "q", "fs"), [(1000.0, 5.0, 48000.0), (0.3, 0.8, 1.0)])
def test_gains_at_the_centre_and_the_ends(f: float, q: float, fs: float) -> None:
    notch = sf.sos_response(sf.notch_filter(f, q, fs), [0.0, f, fs / 2], fs)
    peak = sf.sos_response(sf.peak_filter(f, q, fs), [0.0, f, fs / 2], fs)
    np.testing.assert_allclose(np.abs(notch), [1.0, 0.0, 1.0], rtol=0, atol=1e-12)
    np.testing.assert_allclose(np.abs(peak), [0.0, 1.0, 0.0], rtol=0, atol=1e-12)


@pytest.mark.parametrize(("f", "q", "fs"), [(1000.0, 5.0, 48000.0), (0.3, 0.8, 1.0)])
def test_half_power_edges(f: float, q: float, fs: float) -> None:
    # |notch| = |peak| = 1/sqrt 2 where alpha sin w = |cos w - c|,
    # at w = acos(c / sqrt(1 + alpha^2)) +- atan alpha
    w0 = 2 * math.pi * f / fs
    c, al = math.cos(w0), math.sin(w0) / (2 * q)
    mid, half = math.acos(c / math.sqrt(1 + al * al)), math.atan(al)
    edges = [(mid - half) * fs / (2 * math.pi), (mid + half) * fs / (2 * math.pi)]
    for sos in (sf.notch_filter(f, q, fs), sf.peak_filter(f, q, fs)):
        np.testing.assert_allclose(np.abs(sf.sos_response(sos, edges, fs)), 2**-0.5, rtol=1e-12)


def test_notch_and_peak_sum_to_one() -> None:
    freqs = np.linspace(0.0, 0.5, 41)
    notch = sf.sos_response(sf.notch_filter(0.12, 2.0, 1.0), freqs, 1.0)
    peak = sf.sos_response(sf.peak_filter(0.12, 2.0, 1.0), freqs, 1.0)
    np.testing.assert_allclose(notch + peak, 1.0, rtol=0, atol=1e-14)


def test_only_the_ratio_of_frequency_to_rate_matters() -> None:
    plain = sf.notch_filter(3.0, 2.0, 64.0)
    np.testing.assert_array_equal(sf.notch_filter(3 * 2.0**-1070, 2.0, 2.0**-1064), plain)
    np.testing.assert_array_equal(
        sf.peak_filter(0.375 * 2.0**1023, 2.0, 2.0**1023), sf.peak_filter(0.375, 2.0, 1.0)
    )


@pytest.mark.parametrize("op", [sf.notch_filter, sf.peak_filter])
@pytest.mark.parametrize(
    ("f", "q", "fs"),
    [
        (0.0, 1.0, 1.0),
        (0.5, 1.0, 1.0),
        (0.1, 0.0, 1.0),
        (0.1, -1.0, 1.0),
        (0.1, math.nan, 1.0),
        (0.1, math.inf, 1.0),
        (0.1, 1e20, 1.0),
        (0.1, 1.0, 0.0),
    ],
)
def test_bad_arguments_raise(op: object, f: float, q: float, fs: float) -> None:
    with pytest.raises(ValueError):
        op(f, q, fs)  # type: ignore[operator]
