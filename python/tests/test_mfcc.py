"""MFCC (conventions: MFCC; ADR 0157)."""

from __future__ import annotations

import math

import numpy as np
import pytest

import signalforge as sf


def test_scaling_the_power_changes_only_c0() -> None:
    w = sf.mel_filterbank(24, 512, 16000.0, 100.0, 7000.0)
    p = np.random.default_rng(3).uniform(0.5, 2.0, 257)
    a, b = sf.mfcc(p, w, 13), sf.mfcc(9.0 * p, w, 13)
    assert b[0] - a[0] == pytest.approx(math.sqrt(24) * math.log(9.0), rel=1e-12, abs=0)
    assert b[1:] == pytest.approx(a[1:], abs=1e-12)


def test_matches_dct_of_log_bands() -> None:
    w = sf.mel_filterbank(10, 64, 8000.0, scale="slaney")
    p = np.ones(33)
    bands = np.maximum(w @ p, 1e-10)
    assert sf.mfcc(p, w, 10) == pytest.approx(sf.dct(np.log(bands)), abs=1e-12)


def test_bands_past_the_largest_double_have_finite_logs() -> None:
    # ADR 0830: band 2^1024 passed the doubles, so its log was inf and the DCT raised
    b, ln2 = 2.0**1023, math.log(2)
    want = [2047 * ln2 / math.sqrt(2), ln2 / math.sqrt(2)]
    got = sf.mfcc([b, b], [[1.0, 1.0], [1.0, 0.0]], 2)
    assert list(got) == pytest.approx(want, rel=1e-14, abs=1e-12)
    got = sf.mfcc([1.0, 1.0], [[b, b], [b, 0.0]], 2)
    assert list(got) == pytest.approx(want, rel=1e-14, abs=1e-12)
