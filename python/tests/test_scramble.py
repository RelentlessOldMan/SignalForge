"""Self-synchronizing scramblers (conventions: Scramblers; ADR 0912)."""

import numpy as np
import pytest

import signalforge as sf

V34 = (1 << 23) | (1 << 18) | 1
ATM = (1 << 43) | 1
BASE_R = (1 << 58) | (1 << 39) | 1


def test_by_hand() -> None:
    # 1 + x + x^3: y[t] = x[t] ^ y[t-1] ^ y[t-3], from y[-3..-1] = 0
    got = sf.scramble([1, 0, 0, 1, 1, 0], 0b1011)
    assert got.dtype == np.uint8
    assert got.tolist() == [1, 1, 1, 1, 1, 0]
    assert sf.descramble([1, 1, 1, 1, 1, 0], 0b1011).tolist() == [1, 0, 0, 1, 1, 0]
    # seed 0b100: y[-3] = 1, y[-2] = y[-1] = 0
    assert sf.scramble([0, 0, 0], 0b1011, seed=0b100).tolist() == [1, 1, 1]


def test_zeros_continue_the_lfsr() -> None:
    for poly, seed in ((0b10000001001, 0b1011001110), (V34, 12345), (0b1011, 1)):
        m = poly.bit_length() - 1
        got = sf.scramble(np.zeros(200, dtype=np.uint8), poly, seed=seed)
        assert got.tolist() == sf.lfsr_sequence(poly, m + 200, seed=seed)[m:].tolist()


def test_round_trip() -> None:
    rng = np.random.default_rng(3)
    x = rng.integers(0, 2, 500)
    for poly in (0b1011, V34, ATM, BASE_R):
        for seed in (0, 1, 5):
            y = sf.scramble(x, poly, seed=seed)
            assert sf.descramble(y, poly, seed=seed).tolist() == x.tolist()


def test_descrambler_self_synchronizes() -> None:
    rng = np.random.default_rng(4)
    x = rng.integers(0, 2, 300)
    for poly in (V34, ATM):
        m = poly.bit_length() - 1
        y = sf.scramble(x, poly, seed=987)
        got = sf.descramble(y, poly, seed=0)
        assert got[m:].tolist() == x[m:].tolist()
        assert got[:m].tolist() != x[:m].tolist()


def test_error_multiplication() -> None:
    # one channel error gives one descrambled error per term of the polynomial
    rng = np.random.default_rng(6)
    x = rng.integers(0, 2, 200)
    y = sf.scramble(x, V34)
    y[50] ^= 1
    wrong = np.flatnonzero(sf.descramble(y, V34) != x)
    assert wrong.tolist() == [50, 68, 73]


def test_whitens_a_constant() -> None:
    ones = sf.scramble(np.ones(4000, dtype=np.uint8), V34, seed=1)
    assert abs(int(ones.sum()) - 2000) < 150


@pytest.mark.parametrize("op", ["scramble", "descramble"])
@pytest.mark.parametrize(
    ("kw", "what"),
    [
        ({"bits": [0, 2], "poly": 0b1011}, "bits"),
        ({"bits": [[0, 1]], "poly": 0b1011}, "bits"),
        ({"bits": [0, 1], "poly": 0b1010}, "poly"),
        ({"bits": [0, 1], "poly": 1}, "poly"),
        ({"bits": [0, 1], "poly": -1}, "poly"),
        ({"bits": [0, 1], "poly": (1 << 63) | 1}, "poly"),
        ({"bits": [0, 1], "poly": 11.0}, "poly"),
        ({"bits": [0, 1], "poly": 0b1011, "seed": 8}, "seed"),
        ({"bits": [0, 1], "poly": 0b1011, "seed": -1}, "seed"),
        ({"bits": [0, 1], "poly": 0b1011, "seed": 1.0}, "seed"),
        ({"bits": [2], "poly": 0b1010}, "bits"),
        ({"bits": [0], "poly": 0b1010, "seed": -1}, "poly"),
    ],
)
def test_bad_arguments(op: str, kw: dict[str, object], what: str) -> None:
    with pytest.raises(ValueError, match=f"^{what}"):
        getattr(sf, op)(**kw)


def test_widest() -> None:
    poly = (1 << 62) | 1
    x = np.ones(70, dtype=np.uint8)
    assert sf.descramble(sf.scramble(x, poly, seed=(1 << 62) - 1), poly, seed=(1 << 62) - 1).all()
