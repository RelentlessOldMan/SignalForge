"""Rate 1/n convolutional codes and hard-decision Viterbi decoding (conventions: Convolutional
codes; ADR 0907)."""

import itertools

import numpy as np
import pytest

import signalforge as sf

NASA = [0o171, 0o133]


def test_textbook_example() -> None:
    # the (7, 5) code of K = 3: 1011 and two tail zeros encode to 11 10 00 01 01 11
    got = sf.convolutional_encode([1, 0, 1, 1], 3, [7, 5])
    assert got.dtype == np.uint8
    assert got.tolist() == [1, 1, 1, 0, 0, 0, 0, 1, 0, 1, 1, 1]
    got = sf.convolutional_encode([1, 0, 1, 1], 3, [7, 5], terminate=False)
    assert got.tolist() == [1, 1, 1, 0, 0, 0, 0, 1]
    assert sf.viterbi_decode([1, 1, 1, 0, 0, 0, 0, 1, 0, 1, 1, 1], 3, [7, 5]).tolist() == [
        1,
        0,
        1,
        1,
    ]


def test_linear() -> None:
    # a convolutional code is linear over GF(2): the code of a XOR b is the XOR of the codes
    rng = np.random.default_rng(7)
    a, b = rng.integers(0, 2, 40), rng.integers(0, 2, 40)
    ca, cb = sf.convolutional_encode(a, 7, NASA), sf.convolutional_encode(b, 7, NASA)
    assert (sf.convolutional_encode(a ^ b, 7, NASA) == ca ^ cb).all()


def test_impulse_response_is_the_generators() -> None:
    # a single 1 gives each generator's taps, current input first, interleaved
    got = sf.convolutional_encode([1], 4, [0o13, 0o15, 0o17]).reshape(-1, 3)
    for j, g in enumerate([0o13, 0o15, 0o17]):
        assert got[:, j].tolist() == [(g >> (3 - d)) & 1 for d in range(4)]


def test_clean_round_trip() -> None:
    rng = np.random.default_rng(3)
    for k, gens in ((3, [7, 5]), (7, NASA), (4, [0o13, 0o15, 0o17]), (2, [3, 1])):
        m = rng.integers(0, 2, 200)
        for term in (True, False):
            c = sf.convolutional_encode(m, k, gens, terminate=term)
            assert sf.viterbi_decode(c, k, gens, terminate=term).tolist() == m.tolist()


def test_corrects_every_two_errors_7_5() -> None:
    # the (7, 5) code has free distance 5, so a terminated block corrects any two errors
    m = [1, 1, 0, 1, 0, 0, 1, 0]
    c = sf.convolutional_encode(m, 3, [7, 5])
    for i, j in itertools.combinations(range(len(c)), 2):
        y = c.copy()
        y[[i, j]] ^= 1
        assert sf.viterbi_decode(y, 3, [7, 5]).tolist() == m, (i, j)


def test_corrects_spread_errors_nasa() -> None:
    # free distance 10: four errors spread over a long block are all corrected
    rng = np.random.default_rng(11)
    m = rng.integers(0, 2, 500)
    c = sf.convolutional_encode(m, 7, NASA)
    y = c.copy()
    y[np.arange(10, len(y), 60)] ^= 1
    assert sf.viterbi_decode(y, 7, NASA).tolist() == m.tolist()


def test_maximum_likelihood_by_brute_force() -> None:
    # the decoded message is at the least Hamming distance of all 2^L messages
    rng = np.random.default_rng(5)
    for _ in range(30):
        y = rng.integers(0, 2, 2 * (6 + 2))
        got = sf.viterbi_decode(y, 3, [7, 5])
        best = min(
            int((sf.convolutional_encode(list(m), 3, [7, 5]) != y).sum())
            for m in itertools.product([0, 1], repeat=6)
        )
        assert int((sf.convolutional_encode(got, 3, [7, 5]) != y).sum()) == best


def test_ties_take_the_smaller_predecessor() -> None:
    # one received pair 01 is at distance 1 from both 00 (message 0) and 11 (message 1), so the
    # unterminated decision ties; the tie rule keeps the path from state 0, message 0
    assert sf.viterbi_decode([0, 1], 3, [7, 5], terminate=False).tolist() == [0]
    assert sf.viterbi_decode([1, 0], 3, [7, 5], terminate=False).tolist() == [0]
    # 00 00 01 11 is at distance 3 from both 00 00 00 00 (message 00) and 11 01 01 11 (message 11);
    # the two paths meet in state 0 at the last step, from states 0 and 1, and state 0 wins
    assert sf.viterbi_decode([0, 0, 0, 0, 0, 1, 1, 1], 3, [7, 5]).tolist() == [0, 0]


@pytest.mark.parametrize("op", [sf.convolutional_encode, sf.viterbi_decode])
@pytest.mark.parametrize(
    ("kw", "what"),
    [
        ({"bits": [0, 2], "constraint_length": 3, "generators": [7, 5]}, "bits"),
        ({"bits": [0, 1], "constraint_length": 1, "generators": [1]}, "constraint_length"),
        ({"bits": [0, 1], "constraint_length": 17, "generators": [1]}, "constraint_length"),
        ({"bits": [0, 1], "constraint_length": 3.0, "generators": [7]}, "constraint_length"),
        ({"bits": [0, 1], "constraint_length": 3, "generators": []}, "generators"),
        ({"bits": [0, 1], "constraint_length": 3, "generators": [7, 0]}, "generators"),
        ({"bits": [0, 1], "constraint_length": 3, "generators": [8]}, "generators"),
        ({"bits": [0, 1], "constraint_length": 3, "generators": [7.0]}, "generators"),
        ({"bits": [0, 1], "constraint_length": 3, "generators": 7}, "generators"),
        ({"bits": [5], "constraint_length": 1, "generators": [1]}, "bits"),
        ({"bits": [1], "constraint_length": 0, "generators": []}, "constraint_length"),
    ],
)
def test_bad_arguments(op: object, kw: dict[str, object], what: str) -> None:
    with pytest.raises(ValueError, match=f"^{what}"):
        op(**kw)  # type: ignore[operator]


def test_bad_received_length() -> None:
    with pytest.raises(ValueError, match=r"^bits"):
        sf.viterbi_decode([0, 1, 1], 3, [7, 5])
    with pytest.raises(ValueError, match=r"^bits"):
        sf.viterbi_decode([0, 1], 3, [7, 5])
    with pytest.raises(ValueError, match=r"^bits"):
        sf.viterbi_decode([0, 1, 1, 0, 1], 3, [7, 5])
    with pytest.raises(ValueError, match=r"^bits"):
        sf.viterbi_decode([0] * 8, 3, [7, 5, 3])
    assert sf.viterbi_decode([0, 1, 1, 0], 3, [7, 5], terminate=False).size == 2
