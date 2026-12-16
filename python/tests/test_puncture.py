"""Puncturing and depuncturing (conventions: Puncturing; ADR 0910)."""

import numpy as np
import pytest

import signalforge as sf

R23 = [1, 1, 0, 1]


def test_puncture_keeps_pattern_positions() -> None:
    got = sf.puncture([1, 0, 1, 1, 0, 0, 1, 0], R23)
    assert got.dtype == np.uint8
    assert got.tolist() == [1, 0, 1, 0, 0, 0]
    assert sf.puncture([0, 1, 1, 0, 1], R23).tolist() == [0, 1, 0, 1]
    assert sf.puncture([1, 0, 1], [1, 0, 0, 1, 1]).tolist() == [1]
    assert sf.puncture([], R23).size == 0


def test_depuncture_inserts_erasures() -> None:
    got = sf.depuncture([0.5, -1.25, 2.0, -0.75, 1.0, 3.0], R23, 8)
    assert got.dtype == np.float64
    assert got.tolist() == [0.5, -1.25, 0.0, 2.0, -0.75, 1.0, 0.0, 3.0]
    assert sf.depuncture([1.0, -1.0], R23, 3).tolist() == [1.0, -1.0, 0.0]
    assert sf.depuncture([], R23, 0).size == 0
    # values are placed, not checked
    assert sf.depuncture([np.inf, -1.0], [1, 0, 1], 3).tolist() == [np.inf, 0.0, -1.0]


def test_round_trip() -> None:
    rng = np.random.default_rng(5)
    bits = rng.integers(0, 2, 101)
    pattern = [1, 1, 0, 1, 1, 0]
    llrs = 1.0 - 2.0 * sf.puncture(bits, pattern)
    back = sf.depuncture(llrs, pattern, bits.size)
    kept = np.resize(np.array(pattern, dtype=bool), bits.size)
    assert (back[~kept] == 0).all()
    assert (back[kept] == 1.0 - 2.0 * bits[kept]).all()


def test_punctured_code_decodes() -> None:
    # the K = 7 (171, 133) code punctured to rate 2/3 and 3/4 decodes noiselessly, soft decision
    rng = np.random.default_rng(7)
    msg = rng.integers(0, 2, 120)
    for pattern in (R23, [1, 1, 0, 1, 1, 0]):
        code = sf.convolutional_encode(msg, 7, [0o171, 0o133])
        sent = sf.puncture(code, pattern)
        assert sent.size < code.size
        llrs = sf.depuncture(1.0 - 2.0 * sent, pattern, code.size)
        assert sf.viterbi_decode_soft(llrs, 7, [0o171, 0o133]).tolist() == msg.tolist()


@pytest.mark.parametrize(
    ("kw", "what"),
    [
        ({"bits": [0, 2, 1], "pattern": R23}, "bits"),
        ({"bits": [[0, 1]], "pattern": R23}, "bits"),
        ({"bits": [0, 1], "pattern": []}, "pattern"),
        ({"bits": [0, 1], "pattern": [0, 0, 0]}, "pattern"),
        ({"bits": [0, 1], "pattern": [1, 2]}, "pattern"),
        ({"bits": [0, 1], "pattern": [1, -1]}, "pattern"),
        ({"bits": [0, 1], "pattern": [[1, 1]]}, "pattern"),
        ({"bits": [3], "pattern": []}, "bits"),
    ],
)
def test_puncture_bad_arguments(kw: dict[str, object], what: str) -> None:
    with pytest.raises(ValueError, match=f"^{what}"):
        sf.puncture(**kw)  # type: ignore[arg-type]


@pytest.mark.parametrize(
    ("kw", "what"),
    [
        ({"llrs": [1.0, 2.0, 3.0], "pattern": R23, "length": 3}, "llrs"),
        ({"llrs": [1.0], "pattern": R23, "length": 3}, "llrs"),
        ({"llrs": [[1.0, 2.0]], "pattern": R23, "length": 3}, "llrs"),
        ({"llrs": [1j, 2.0], "pattern": R23, "length": 3}, "llrs"),
        ({"llrs": [], "pattern": R23, "length": -1}, "length"),
        ({"llrs": [], "pattern": R23, "length": 1.0}, "length"),
        ({"llrs": [], "pattern": [], "length": 0}, "pattern"),
        ({"llrs": [], "pattern": [0], "length": 0}, "pattern"),
        ({"llrs": [1.0], "pattern": [2], "length": 1}, "pattern"),
        ({"llrs": [], "pattern": [], "length": -1}, "pattern"),
        ({"llrs": [1.0], "pattern": [1], "length": -1}, "length"),
        ({"llrs": [[1.0]], "pattern": [], "length": -1}, "llrs"),
    ],
)
def test_depuncture_bad_arguments(kw: dict[str, object], what: str) -> None:
    with pytest.raises(ValueError, match=f"^{what}"):
        sf.depuncture(**kw)  # type: ignore[arg-type]
