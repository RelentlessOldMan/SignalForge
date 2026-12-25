"""Convolutional interleaving (conventions: Convolutional interleaving; ADR 0915)."""

import numpy as np
import pytest

import signalforge as sf


def test_by_hand() -> None:
    x = np.arange(1, 13)
    got = sf.convolutional_interleave(x, 3, 1)
    assert got.tolist() == [1, 0, 0, 4, 2, 0, 7, 5, 3, 10, 8, 6]
    assert got.dtype == x.dtype


def test_index_past_64_bits() -> None:
    x = np.arange(1, 6)
    big = 2**31 - 1
    assert sf.convolutional_interleave(x, big, big).tolist() == [1, 0, 0, 0, 0]
    assert sf.convolutional_deinterleave(x, big, big).tolist() == [0] * 5
    assert sf.convolutional_interleave(np.arange(4), 3, 2**62).tolist() == [0, 0, 0, 3]
    assert sf.convolutional_interleave(np.arange(4), 2, 2**63).tolist() == [0, 0, 2, 0]
    assert sf.convolutional_deinterleave(np.arange(4), 3, 2**62).tolist() == [0, 0, 2, 0]
    assert sf.convolutional_deinterleave(np.arange(4), 2, 2**63).tolist() == [0, 1, 0, 3]
    assert sf.convolutional_interleave(np.arange(4), 10**30, 0).tolist() == [0, 1, 2, 3]
    assert sf.convolutional_deinterleave(np.arange(4), 10**30, 0).tolist() == [0, 1, 2, 3]
    assert sf.convolutional_interleave(np.arange(4), 10**30, 1).tolist() == [0, 0, 0, 0]


@pytest.mark.parametrize(("b", "m"), [(1, 3), (2, 2), (3, 1), (4, 3), (12, 17), (5, 0)])
def test_round_trip_delay(b: int, m: int) -> None:
    rng = np.random.default_rng(b * 100 + m)
    x = rng.standard_normal(700)
    d = (b - 1) * m * b
    y = sf.convolutional_interleave(np.concatenate([x, np.zeros(d)]), b, m)
    back = sf.convolutional_deinterleave(y, b, m)
    assert back[:d].tolist() == [0.0] * d
    assert back[d:].tolist() == x.tolist()


def test_spreads_a_burst() -> None:
    # channel value p on branch i = p mod B leaves the deinterleaver at p + (B - 1 - i)*M*B, so a
    # burst of B channel errors lands at least M*B - 1 apart, exactly that from branch 0
    b, m = 6, 4
    for start, gaps in ((198, [23] * 5), (200, [23, 23, 23, 29, 23])):
        hit = np.zeros(400)
        hit[start : start + b] = 1
        where = np.flatnonzero(sf.convolutional_deinterleave(hit, b, m))
        assert np.diff(where).tolist() == gaps
        assert min(gaps) == m * b - 1


def test_complex_and_bits() -> None:
    z = np.array([1 + 2j, 3j, -1, 2.5])
    assert sf.convolutional_interleave(z, 2, 1).tolist() == [1 + 2j, 0, -1, 3j]
    bits = np.array([1, 1, 1, 1], dtype=np.uint8)
    got = sf.convolutional_interleave(bits, 2, 1)
    assert got.dtype == np.uint8 and got.tolist() == [1, 0, 1, 1]


def test_input_untouched() -> None:
    x = np.arange(1.0, 9.0)
    sf.convolutional_deinterleave(x, 2, 1)
    assert x.tolist() == list(np.arange(1.0, 9.0))


@pytest.mark.parametrize("op", ["convolutional_interleave", "convolutional_deinterleave"])
@pytest.mark.parametrize(
    ("values", "b", "m", "what"),
    [
        ([[1.0, 2.0]], 2, 1, "values"),
        ([1.0, 2.0], 0, 1, "branches"),
        ([1.0], -2, 1, "branches"),
        ([1.0], 2, -1, "delay"),
        ([1.0], 2.0, 1, "branches"),
        ([1.0], 0, -1, "branches"),
        ([[1.0]], 0, -1, "values"),
    ],
)
def test_bad_arguments(op: str, values: object, b: object, m: object, what: str) -> None:
    with pytest.raises(ValueError, match=rf"^{what}"):
        getattr(sf, op)(values, b, m)
