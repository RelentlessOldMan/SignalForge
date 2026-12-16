"""LFSR sequences and Gold codes (conventions: LFSR sequences and Gold codes; ADR 0909)."""

import numpy as np
import pytest

import signalforge as sf

G1 = (1 << 10) | (1 << 3) | 1
G2 = (1 << 10) | (1 << 9) | (1 << 8) | (1 << 6) | (1 << 3) | (1 << 2) | 1
P5A, P5B = 0o45, 0o75


def _pm(bits: np.ndarray) -> np.ndarray:
    return 1 - 2 * bits.astype(np.int64)


def _cyclic(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    x, y = _pm(a), _pm(b)
    return np.array([int((x * np.roll(y, k)).sum()) for k in range(x.size)])


def test_lfsr_matches_prbs() -> None:
    # the O.150 polynomial x^m + x^k + 1 is the recurrence prbs uses, from the same seed
    for m, k in ((7, 6), (9, 5), (11, 9), (15, 14)):
        poly = (1 << m) | (1 << k) | 1
        assert sf.lfsr_sequence(poly, 300).tolist() == sf.prbs(m, 300).tolist()
        assert sf.lfsr_sequence(poly, 50, seed=5).tolist() == sf.prbs(m, 50, seed=5).tolist()


def test_lfsr_seed_is_the_first_bits() -> None:
    got = sf.lfsr_sequence(G1, 10, seed=0b1011001110)
    assert got.dtype == np.uint8
    assert got.tolist() == [1, 0, 1, 1, 0, 0, 1, 1, 1, 0]


def test_lfsr_primitive_has_full_period_and_balance() -> None:
    for poly in (G1, G2, P5A, P5B, 0o211):
        m = poly.bit_length() - 1
        n = (1 << m) - 1
        a = sf.lfsr_sequence(poly, 2 * n)
        assert (a[:n] == a[n:]).all()
        assert int(a[:n].sum()) == 1 << (m - 1)  # one more 1 than 0s
        r = _cyclic(a[:n], a[:n])
        assert r[0] == n
        assert (r[1:] == -1).all()


def test_gps_first_chips() -> None:
    # IS-GPS-200: the C/A code's first 10 chips in octal, with each PRN's G2 delay
    for delay, octal in ((5, 0o1440), (6, 0o1620), (17, 0o1133), (139, 0o1131), (862, 0o1712)):
        c = sf.gold_code(G1, G2, delay)
        assert c.size == 1023
        assert int("".join(map(str, c[:10].tolist())), 2) == octal


def test_gold_preferred_pair_three_valued() -> None:
    # Gold: the cross-correlations of a preferred pair's codes take only -1, -t(m) and t(m) - 2,
    # with t = 2^((m+2)/2) + 1 for even m and 2^((m+1)/2) + 1 for odd m
    for p1, p2, t in ((G1, G2, 65), (P5A, P5B, 9)):
        codes = [sf.gold_code(p1, p2, s) for s in (0, 1, 7, 20)]
        for i in range(len(codes)):
            for j in range(i + 1, len(codes)):
                assert set(_cyclic(codes[i], codes[j]).tolist()) <= {-1, -t, t - 2}


def test_gold_is_xor_of_sequences() -> None:
    n = 31
    a, b = sf.lfsr_sequence(P5A, n), sf.lfsr_sequence(P5B, n)
    for s in (0, 1, 30):
        assert sf.gold_code(P5A, P5B, s).tolist() == (a ^ np.roll(b, s)).tolist()


@pytest.mark.parametrize(
    ("kw", "what"),
    [
        ({"poly": 0b110, "num_bits": 4}, "poly"),
        ({"poly": 1, "num_bits": 4}, "poly"),
        ({"poly": 0, "num_bits": 4}, "poly"),
        ({"poly": -3, "num_bits": 4}, "poly"),
        ({"poly": (1 << 31) | 1, "num_bits": 4}, "poly"),
        ({"poly": 7.0, "num_bits": 4}, "poly"),
        ({"poly": True, "num_bits": 4}, "poly"),
        ({"poly": 0b1011, "num_bits": -1}, "num_bits"),
        ({"poly": 0b1011, "num_bits": 4.0}, "num_bits"),
        ({"poly": 0b1011, "num_bits": 4, "seed": 0}, "seed"),
        ({"poly": 0b1011, "num_bits": 4, "seed": 8}, "seed"),
        ({"poly": 0b1011, "num_bits": 4, "seed": 1.0}, "seed"),
        ({"poly": 0b110, "num_bits": -1}, "poly"),
        ({"poly": 0b1011, "num_bits": -1, "seed": 0}, "num_bits"),
    ],
)
def test_lfsr_bad_arguments(kw: dict[str, object], what: str) -> None:
    with pytest.raises(ValueError, match=f"^{what}"):
        sf.lfsr_sequence(**kw)  # type: ignore[arg-type]


@pytest.mark.parametrize(
    ("kw", "what"),
    [
        ({"poly1": 0b110, "poly2": 0b111, "shift": 0}, "poly1"),
        ({"poly1": 0b111, "poly2": 0b110, "shift": 0}, "poly2"),
        ({"poly1": 0b11, "poly2": 0b11, "shift": 0}, "poly1"),
        ({"poly1": (1 << 25) | 1, "poly2": (1 << 25) | 1, "shift": 0}, "poly1"),
        ({"poly1": 0b111, "poly2": 0b1011, "shift": 0}, "poly2"),
        ({"poly1": 0b1011, "poly2": 0b111, "shift": 0}, "poly2"),
        ({"poly1": 0b111, "poly2": 0b111, "shift": 3}, "shift"),
        ({"poly1": 0b111, "poly2": 0b111, "shift": -1}, "shift"),
        ({"poly1": 0b111, "poly2": 0b111, "shift": 1.0}, "shift"),
        ({"poly1": 0b110, "poly2": 0b1011, "shift": 0}, "poly1"),
        ({"poly1": 0b111, "poly2": 0b1011, "shift": -1}, "poly2"),
    ],
)
def test_gold_bad_arguments(kw: dict[str, object], what: str) -> None:
    with pytest.raises(ValueError, match=f"^{what}"):
        sf.gold_code(**kw)  # type: ignore[arg-type]
