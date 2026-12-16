"""Extended Hamming codes (conventions: Extended Hamming codes; ADR 0917)."""

import itertools

import numpy as np
import pytest

import signalforge as sf


def test_by_hand() -> None:
    assert sf.extended_hamming_encode([1, 0, 1, 1], 3).tolist() == [0, 1, 1, 0, 0, 1, 1, 0]
    got = sf.extended_hamming_decode([1, 0, 1, 0, 0, 1, 1, 0], 3)
    assert got.bits.tolist() == [1, 0, 1, 1]
    assert got.status.tolist() == [2]


@pytest.mark.parametrize("r", [2, 3, 4, 5])
def test_is_hamming_plus_parity(r: int) -> None:
    n = (1 << r) - 1
    data = np.random.default_rng(r).integers(0, 2, 3 * (n - r))
    code = sf.extended_hamming_encode(data, r).reshape(3, n + 1)
    assert code.dtype == np.uint8
    np.testing.assert_array_equal(code[:, :n].ravel(), sf.hamming_encode(data, r))
    assert not np.any(code.sum(axis=1) % 2)


@pytest.mark.parametrize("r", [2, 3, 4])
def test_every_single_and_double_error(r: int) -> None:
    size = 1 << r
    data = np.random.default_rng(10 + r).integers(0, 2, size - 1 - r)
    word = sf.extended_hamming_encode(data, r)
    clean = sf.extended_hamming_decode(word, r)
    np.testing.assert_array_equal(clean.bits, data)
    assert clean.status.tolist() == [0]
    for e in range(size):
        y = word.copy()
        y[e] ^= 1
        got = sf.extended_hamming_decode(y, r)
        np.testing.assert_array_equal(got.bits, data)
        assert got.status.tolist() == [1]
    where = np.flatnonzero(np.arange(1, size) & np.arange(size - 1))
    for e1, e2 in itertools.combinations(range(size), 2):
        y = word.copy()
        y[[e1, e2]] ^= 1
        got = sf.extended_hamming_decode(y, r)
        assert got.status.tolist() == [2]
        np.testing.assert_array_equal(got.bits, y[where])


def test_blocks_are_independent() -> None:
    data = np.random.default_rng(5).integers(0, 2, 44)
    y = sf.extended_hamming_encode(data, 4)
    y[[3, 16 + 5, 16 + 9, 48 + 15]] ^= 1
    got = sf.extended_hamming_decode(y, 4)
    assert got.status.tolist() == [1, 2, 0, 1]
    np.testing.assert_array_equal(got.bits[:11], data[:11])
    np.testing.assert_array_equal(got.bits[22:], data[22:])


def test_decode_leaves_input_alone() -> None:
    y = np.array([0, 1, 1, 0, 1, 1, 1, 0], dtype=np.uint8)
    sf.extended_hamming_decode(y, 3)
    assert y.tolist() == [0, 1, 1, 0, 1, 1, 1, 0]


def test_empty() -> None:
    assert sf.extended_hamming_encode([], 3).size == 0
    got = sf.extended_hamming_decode([], 3)
    assert got.bits.size == 0
    assert got.status.size == 0


@pytest.mark.parametrize(
    ("bits", "r", "what"),
    [
        ([0, 2, 0, 1], 3, "bits"),
        ([0, 1, 0, 1], 1, "parity_bits"),
        ([0, 1, 0, 1], 17, "parity_bits"),
        ([0, 1, 0], 3, "bits"),
        ([3], 1, "bits"),
    ],
)
def test_bad_encode(bits: list[int], r: int, what: str) -> None:
    with pytest.raises(ValueError, match=rf"^{what}"):
        sf.extended_hamming_encode(bits, r)


@pytest.mark.parametrize(
    ("bits", "r", "what"),
    [
        ([0, 1, 0, 1, 0, 0, 2, 0], 3, "bits"),
        ([0] * 8, 0, "parity_bits"),
        ([0] * 7, 3, "bits"),
        ([0] * 8, 17, "parity_bits"),
    ],
)
def test_bad_decode(bits: list[int], r: int, what: str) -> None:
    with pytest.raises(ValueError, match=rf"^{what}"):
        sf.extended_hamming_decode(bits, r)
