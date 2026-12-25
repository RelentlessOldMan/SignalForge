"""Binary symmetric and Gilbert-Elliott bit errors (conventions: Channel, Bit errors; ADR 0935)."""

from __future__ import annotations

import math
from typing import Any

import numpy as np
import pytest

import signalforge as sf


def test_binary_symmetric_rate() -> None:
    # 2 * 10^5 bits at p = 0.1: standard error under 0.0007
    bits = np.random.default_rng(1).integers(0, 2, 200_000)
    out = sf.binary_symmetric(bits, 0.1, seed=4)
    assert out.dtype == np.uint8
    assert abs(np.mean(out != bits) - 0.1) < 0.004


def test_gilbert_elliott_rate_and_bursts() -> None:
    # classic Gilbert: good clean, bad always wrong, so the errors are the bad runs, whose
    # lengths are geometric with mean 1/p_bg
    gb, bg = 0.02, 0.25
    bits = np.zeros(400_000, dtype=np.uint8)
    e = sf.gilbert_elliott(bits, gb, bg, 0.0, 1.0, seed=2).astype(int)
    assert abs(e.mean() - gb / (gb + bg)) < 0.01
    edges = np.diff(np.concatenate([[0], e, [0]]))
    lengths = np.flatnonzero(edges == -1) - np.flatnonzero(edges == 1)
    assert abs(lengths.mean() - 1 / bg) < 0.15
    # P(next is an error | this is one) = 1 - p_bg
    assert abs(np.mean(e[1:][e[:-1] == 1]) - (1 - bg)) < 0.02


def test_gilbert_elliott_matches_its_rate() -> None:
    gb, bg, eg, eb = 0.05, 0.2, 0.01, 0.5
    e = sf.gilbert_elliott(np.ones(300_000, dtype=np.uint8), gb, bg, eg, eb, seed=7) == 0
    assert abs(e.mean() - sf.gilbert_elliott_error_rate(gb, bg, eg, eb)) < 0.006


def test_first_state_is_stationary() -> None:
    # the first bit's error probability is the stationary rate, not the good state's
    gb, bg = 0.3, 0.2
    first = [sf.gilbert_elliott([0], gb, bg, 0.0, 1.0, seed=s)[0] for s in range(4000)]
    assert abs(np.mean(first) - 0.6) < 0.03


def test_errors_flip_bits() -> None:
    bits = np.random.default_rng(3).integers(0, 2, 1000)
    a = sf.gilbert_elliott(bits, 0.1, 0.3, 0.05, 0.5, seed=11)
    b = sf.gilbert_elliott(np.zeros(1000, dtype=np.uint8), 0.1, 0.3, 0.05, 0.5, seed=11)
    np.testing.assert_array_equal(a ^ bits, b)
    c = sf.binary_symmetric(bits, 0.2, seed=11)
    d = sf.binary_symmetric(np.zeros(1000, dtype=np.uint8), 0.2, seed=11)
    np.testing.assert_array_equal(c ^ bits, d)


def test_seeded_runs_repeat() -> None:
    np.testing.assert_array_equal(
        sf.gilbert_elliott(np.zeros(60, dtype=np.uint8), 0.2, 0.3, 0.1, 0.6, seed=6),
        sf.gilbert_elliott(np.zeros(60, dtype=np.uint8), 0.2, 0.3, 0.1, 0.6, seed=6),
    )


def test_error_rate_limits() -> None:
    assert sf.gilbert_elliott_error_rate(0.0, 0.5, 0.125, 0.75) == 0.125
    assert sf.gilbert_elliott_error_rate(1.0, 0.0, 0.125, 0.75) == 0.75


def test_error_rate_at_the_ends_of_the_doubles() -> None:
    # by hand (ADR 0943): equal transition probabilities weight the states 1/2 each, however small;
    # p_bg e_g underflowed for these, giving 0
    assert sf.gilbert_elliott_error_rate(5e-324, 5e-324, 0.5, 0.5) == 0.5
    assert sf.gilbert_elliott_error_rate(1e-200, 1e-200, 1e-200, 3e-200) == 2e-200
    # the bad state's weight 1/(1 + 1e-20) rounds to 1, the good state's is 1e-20
    assert sf.gilbert_elliott_error_rate(1.0, 1e-20, 1.0, 0.0) == 1e-20


@pytest.mark.parametrize(
    ("kw", "match"),
    [
        ({"p_good_to_bad": 0.0, "p_bad_to_good": 0.0}, "p_good_to_bad"),
        ({"p_good_to_bad": 1.5}, "p_good_to_bad"),
        ({"p_bad_to_good": -0.5}, "p_bad_to_good"),
        ({"p_bad_to_good": math.nan}, "p_bad_to_good"),
        ({"error_good": math.nan}, "error_good"),
        ({"error_good": -0.1}, "error_good"),
        ({"error_bad": 2.0}, "error_bad"),
    ],
)
def test_gilbert_elliott_rejects(kw: dict[str, Any], match: str) -> None:
    args: dict[str, Any] = {
        "p_good_to_bad": 0.1,
        "p_bad_to_good": 0.5,
        "error_good": 0.0,
        "error_bad": 0.5,
    }
    with pytest.raises(ValueError, match=match):
        sf.gilbert_elliott([0, 1], **{**args, **kw}, seed=1)
    with pytest.raises(ValueError, match=match):
        sf.gilbert_elliott_error_rate(**{**args, **kw})


def test_rejects_bits_probability_and_seed() -> None:
    for p in (-0.1, 1.5, math.nan):
        with pytest.raises(ValueError, match="error_probability"):
            sf.binary_symmetric([0, 1], p, seed=1)
    with pytest.raises(ValueError, match="bits"):
        sf.binary_symmetric([0, 2], 0.5, seed=1)
    with pytest.raises(ValueError, match="bits"):
        sf.gilbert_elliott([[0]], 0.1, 0.5, 0.0, 0.5, seed=1)
    with pytest.raises(ValueError, match="seed"):
        sf.binary_symmetric([0], 0.5, seed=-1)
    with pytest.raises(ValueError, match="seed"):
        sf.gilbert_elliott([0], 0.1, 0.5, 0.0, 0.5, seed=-1)
