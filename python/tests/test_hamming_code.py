"""Hamming codes (conventions: Hamming codes; ADR 0914)."""

import numpy as np
import pytest

import signalforge as sf


def test_hamming_7_4_by_hand() -> None:
    # positions 1..7: p1 p2 d1 p4 d2 d3 d4; data 1011
    # p1 = d1^d2^d4 = 0, p2 = d1^d3^d4 = 1, p4 = d2^d3^d4 = 0
    got = sf.hamming_encode([1, 0, 1, 1], 3)
    assert got.dtype == np.uint8
    assert got.tolist() == [0, 1, 1, 0, 0, 1, 1]
    assert sf.hamming_decode([0, 1, 1, 0, 0, 1, 1], 3).tolist() == [1, 0, 1, 1]
    # an error at position 5 (index 4) gives syndrome 5 and is corrected
    assert sf.hamming_decode([0, 1, 1, 0, 1, 1, 1], 3).tolist() == [1, 0, 1, 1]


def test_repetition_code() -> None:
    assert sf.hamming_encode([1, 0], 2).tolist() == [1, 1, 1, 0, 0, 0]
    assert sf.hamming_decode([1, 0, 1, 0, 0, 1], 2).tolist() == [1, 0]


@pytest.mark.parametrize("r", [2, 3, 4, 5, 8])
def test_corrects_every_single_error(r: int) -> None:
    n = 2**r - 1
    k = n - r
    rng = np.random.default_rng(r)
    data = rng.integers(0, 2, 3 * k)
    code = sf.hamming_encode(data, r)
    assert code.size == 3 * n
    assert sf.hamming_decode(code, r).tolist() == data.tolist()
    for i in range(n):
        y = code.copy()
        y[i] ^= 1
        y[n + (i * 7) % n] ^= 1
        assert sf.hamming_decode(y, r).tolist() == data.tolist()


def test_parity_checks_hold() -> None:
    rng = np.random.default_rng(1)
    for r in (3, 4, 6):
        n = 2**r - 1
        data = rng.integers(0, 2, n - r)
        c = sf.hamming_encode(data, r)
        positions = np.flatnonzero(c) + 1
        assert np.bitwise_xor.reduce(positions, initial=0) == 0
        # data bits sit at the non-power-of-two positions, in order
        data_positions = [p for p in range(1, n + 1) if p & (p - 1)]
        assert c[np.array(data_positions) - 1].tolist() == data.tolist()


def test_minimum_distance_three() -> None:
    words = [sf.hamming_encode([(v >> i) & 1 for i in range(4)], 3) for v in range(16)]
    d = min(int(np.sum(a != b)) for i, a in enumerate(words) for b in words[i + 1 :])
    assert d == 3


def test_double_error_miscorrects() -> None:
    # a perfect code: two errors land on a third, wrong, codeword
    c = sf.hamming_encode([0, 0, 0, 0], 3)
    c[0] ^= 1
    c[1] ^= 1
    assert sf.hamming_decode(c, 3).tolist() != [0, 0, 0, 0]


def test_empty() -> None:
    assert sf.hamming_encode([], 3).size == 0
    assert sf.hamming_decode([], 3).size == 0


@pytest.mark.parametrize(
    ("op", "bits", "r", "what"),
    [
        ("hamming_encode", [0, 2, 0, 1], 3, "bits"),
        ("hamming_encode", [[0, 1, 0, 1]], 3, "bits"),
        ("hamming_encode", [0, 1, 0, 1], 1, "parity_bits"),
        ("hamming_encode", [0, 1, 0, 1], 17, "parity_bits"),
        ("hamming_encode", [0, 1, 0, 1], 3.0, "parity_bits"),
        ("hamming_encode", [0, 1, 0], 3, "bits"),
        ("hamming_encode", [0, 1, 0, 1, 1], 3, "bits"),
        ("hamming_decode", [0, 1, 0, 1, 0, 0, 2], 3, "bits"),
        ("hamming_decode", [0, 1, 0, 1, 0, 0, 1], 0, "parity_bits"),
        ("hamming_decode", [0, 1, 0, 1], 3, "bits"),
        ("hamming_decode", [0, 1, 0, 1, 0, 0, 1, 1], 3, "bits"),
        ("hamming_decode", [2], 1, "bits"),
        ("hamming_decode", [0], 1, "parity_bits"),
    ],
)
def test_bad_arguments(op: str, bits: list[object], r: object, what: str) -> None:
    with pytest.raises(ValueError, match=rf"^{what}"):
        getattr(sf, op)(bits, r)


def test_decode_leaves_input_alone() -> None:
    y = np.array([0, 1, 1, 0, 1, 1, 1], dtype=np.uint8)
    assert sf.hamming_decode(y, 3).tolist() == [1, 0, 1, 1]
    assert y.tolist() == [0, 1, 1, 0, 1, 1, 1]
