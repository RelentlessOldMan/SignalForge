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


def test_soft_with_unit_llrs_is_hard() -> None:
    # LLRs of 1 - 2b make each branch cost the Hamming distance, so the two decoders agree,
    # ties included
    rng = np.random.default_rng(8)
    for k, gens in ((3, [7, 5]), (4, [0o13, 0o15, 0o17]), (5, [0o23, 0o35])):
        for size in (0, 4, 10, 40):
            y = rng.integers(0, 2, len(gens) * (size + k - 1))
            for term in (True, False):
                soft = sf.viterbi_decode_soft(1.0 - 2.0 * y, k, gens, terminate=term)
                assert soft.tolist() == sf.viterbi_decode(y, k, gens, terminate=term).tolist()


def test_soft_maximum_likelihood_by_brute_force() -> None:
    # the decoded message maximizes the correlation of 1 - 2c with the LLRs
    rng = np.random.default_rng(9)
    msgs = [np.array(m) for m in itertools.product([0, 1], repeat=6)]
    for _ in range(30):
        y = rng.normal(0.0, 2.0, 2 * (6 + 2))
        got = sf.viterbi_decode_soft(y, 3, [7, 5])
        corr = [
            float(((1.0 - 2.0 * sf.convolutional_encode(m, 3, [7, 5])) * y).sum()) for m in msgs
        ]
        mine = float(((1.0 - 2.0 * sf.convolutional_encode(got, 3, [7, 5])) * y).sum())
        assert mine == pytest.approx(max(corr), abs=1e-12)


def test_soft_scale_invariant() -> None:
    # scaling every LLR by a power of 2 scales every cost exactly, so the decisions stay the same,
    # also when the costs are far above any starting value but infinity
    rng = np.random.default_rng(12)
    for term in (True, False):
        y = rng.normal(0.0, 2.0, 2 * 30)
        want = sf.viterbi_decode_soft(y, 4, [0o13, 0o17], terminate=term).tolist()
        for e in (-40, 30, 900, 1020):
            got = sf.viterbi_decode_soft(np.ldexp(y, e), 4, [0o13, 0o17], terminate=term)
            assert got.tolist() == want


def test_soft_corrects_what_hard_cannot() -> None:
    # three wrong signs in a (7, 5) block are too many for hard decisions; when they are weak and
    # the rest confident, soft decoding still finds the message
    m = [1, 0, 1, 1, 0, 0, 1, 0]
    c = sf.convolutional_encode(m, 3, [7, 5])
    y = 4.0 * (1.0 - 2.0 * c)
    y[[0, 1, 2]] *= -0.1
    assert sf.viterbi_decode([1 if v < 0 else 0 for v in y], 3, [7, 5]).tolist() != m
    assert sf.viterbi_decode_soft(y, 3, [7, 5]).tolist() == m


def test_soft_with_bpsk_demapper() -> None:
    # bpsk_demap_llr's LLRs, positive for 0, feed the decoder directly
    rng = np.random.default_rng(10)
    m = rng.integers(0, 2, 300)
    s = sf.bpsk_map(sf.convolutional_encode(m, 7, NASA))
    y = s + rng.normal(0.0, 0.5, s.size)
    assert sf.viterbi_decode_soft(sf.bpsk_demap_llr(y, 0.5), 7, NASA).tolist() == m.tolist()


@pytest.mark.parametrize(
    ("kw", "what"),
    [
        ({"llrs": [1.0, np.nan, 1.0, 1.0], "constraint_length": 3, "generators": [7, 5]}, "llrs"),
        ({"llrs": [-np.inf, 1.0, 1.0, 1.0], "constraint_length": 3, "generators": [7, 5]}, "llrs"),
        ({"llrs": [[1.0, 1.0], [1.0, 1.0]], "constraint_length": 3, "generators": [7, 5]}, "llrs"),
        ({"llrs": [1j, 1.0], "constraint_length": 3, "generators": [7, 5]}, "llrs"),
        ({"llrs": ["a", 1.0], "constraint_length": 3, "generators": [7, 5]}, "llrs"),
        ({"llrs": [1.0, 1.0], "constraint_length": 1, "generators": [1]}, "constraint_length"),
        ({"llrs": [1.0, 1.0], "constraint_length": 17, "generators": [1]}, "constraint_length"),
        ({"llrs": [1.0, 1.0], "constraint_length": 3, "generators": []}, "generators"),
        ({"llrs": [1.0, 1.0], "constraint_length": 3, "generators": [7, 8]}, "generators"),
        ({"llrs": [1.0, 1.0], "constraint_length": 3, "generators": [7, 0]}, "generators"),
        ({"llrs": [1.0] * 5, "constraint_length": 3, "generators": [7, 5]}, "llrs"),
        ({"llrs": [1.0] * 2, "constraint_length": 3, "generators": [7, 5]}, "llrs"),
        ({"llrs": [np.nan], "constraint_length": 1, "generators": [1]}, "llrs"),
    ],
)
def test_soft_bad_arguments(kw: dict[str, object], what: str) -> None:
    with pytest.raises(ValueError, match=f"^{what}"):
        sf.viterbi_decode_soft(**kw)  # type: ignore[arg-type]
