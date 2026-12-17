"""The binary erasure channel (conventions: Channel, Bit errors; ADR 0938)."""

from __future__ import annotations

import math
from typing import Any

import numpy as np
import pytest

import signalforge as sf


def test_erases_at_the_rate_and_keeps_the_rest() -> None:
    bits = np.random.default_rng(1).integers(0, 2, 200000)
    out = sf.binary_erasure(bits, 0.3, seed=7)
    erased = out == 0
    # binomial: the standard error of the fraction is sqrt(0.21/200000), about 1e-3
    assert abs(erased.mean() - 0.3) < 5e-3
    np.testing.assert_array_equal(out[~erased], 1.0 - 2.0 * bits[~erased])
    assert set(np.unique(out).tolist()) == {-1.0, 0.0, 1.0}


def test_erasures_are_independent() -> None:
    out = sf.binary_erasure(np.zeros(200000, dtype=np.uint8), 0.4, seed=3)
    e = out == 0
    # P(erased | the one before erased) is p for independent draws
    assert abs(e[1:][e[:-1]].mean() - 0.4) < 6e-3


def test_seed_and_generator() -> None:
    bits = [0, 1, 1, 0, 1] * 20
    a = sf.binary_erasure(bits, 0.5, seed=11)
    np.testing.assert_array_equal(a, sf.binary_erasure(bits, 0.5, seed=11))
    np.testing.assert_array_equal(a, sf.binary_erasure(bits, 0.5, seed=np.random.default_rng(11)))


def test_viterbi_fills_the_erasures() -> None:
    # the rate-1/2, K = 7 code (171, 133) has free distance 10: a few scattered erasures in each
    # stretch of the trellis leave the message to the code bits that arrived
    msg = np.random.default_rng(2).integers(0, 2, 2000)
    coded = sf.convolutional_encode(msg, 7, [0o171, 0o133])
    llrs = sf.binary_erasure(coded, 0.1, seed=4)
    assert (llrs == 0).sum() > 300
    np.testing.assert_array_equal(sf.viterbi_decode_soft(llrs, 7, [0o171, 0o133]), msg)


def test_empty() -> None:
    assert sf.binary_erasure([], 0.5, seed=0).size == 0


@pytest.mark.parametrize(
    ("kw", "match"),
    [
        ({"erasure_probability": -0.1}, "erasure_probability"),
        ({"erasure_probability": 1.5}, "erasure_probability"),
        ({"erasure_probability": math.nan}, "erasure_probability"),
        ({"bits": [0, 2]}, "bits"),
        ({"seed": -1}, "seed"),
    ],
)
def test_rejects(kw: dict[str, Any], match: str) -> None:
    args: dict[str, Any] = {"bits": [0, 1, 1], "erasure_probability": 0.5, "seed": 1}
    with pytest.raises(ValueError, match=match):
        sf.binary_erasure(**{**args, **kw})
