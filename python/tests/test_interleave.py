"""Block interleaving (conventions: Block interleaving; ADR 0911)."""

import numpy as np
import pytest

import signalforge as sf


def test_interleave_writes_rows_reads_columns() -> None:
    got = sf.block_interleave([0, 1, 2, 3, 4, 5], 2, 3)
    # rows [0 1 2] and [3 4 5], read down each column
    assert got.tolist() == [0, 3, 1, 4, 2, 5]
    assert sf.block_interleave(np.arange(12), 3, 4).tolist() == [
        0,
        4,
        8,
        1,
        5,
        9,
        2,
        6,
        10,
        3,
        7,
        11,
    ]


def test_blocks_are_independent() -> None:
    x = np.arange(18)
    got = sf.block_interleave(x, 2, 3)
    for b in range(3):
        assert got[6 * b : 6 * b + 6].tolist() == (np.array([0, 3, 1, 4, 2, 5]) + 6 * b).tolist()


def test_dtype_kept() -> None:
    assert sf.block_interleave(np.array([1, 0, 1, 1], dtype=np.uint8), 2, 2).dtype == np.uint8
    z = np.array([1 + 2j, 3j, -1.0, 2.5])
    got = sf.block_interleave(z, 2, 2)
    assert got.dtype == np.complex128
    assert got.tolist() == [1 + 2j, -1.0, 3j, 2.5]
    assert sf.block_interleave([], 3, 5).size == 0


def test_output_is_a_copy() -> None:
    for op in (sf.block_interleave, sf.block_deinterleave):
        for r, c in ((1, 6), (6, 1), (2, 3)):
            x = np.arange(6.0)
            op(x, r, c)[0] = 99.0
            assert x[0] == 0.0


def test_inverse_and_transpose() -> None:
    rng = np.random.default_rng(11)
    for r, c in ((1, 1), (1, 7), (7, 1), (3, 5), (8, 6)):
        x = rng.standard_normal(4 * r * c)
        y = sf.block_interleave(x, r, c)
        assert sf.block_deinterleave(y, r, c).tolist() == x.tolist()
        assert sf.block_interleave(y, c, r).tolist() == x.tolist()
        assert sf.block_deinterleave(x, r, c).tolist() == sf.block_interleave(x, c, r).tolist()


def test_burst_is_spread() -> None:
    # a burst of R consecutive errors after interleaving lands at least C apart once deinterleaved
    r, c = 4, 6
    errors = np.zeros(r * c, dtype=np.uint8)
    errors[5 : 5 + r] = 1
    where = np.flatnonzero(sf.block_deinterleave(errors, r, c))
    assert where.size == r
    assert (np.diff(where) >= c - 1).all()


@pytest.mark.parametrize("op", ["block_interleave", "block_deinterleave"])
@pytest.mark.parametrize(
    ("kw", "what"),
    [
        ({"values": [[0, 1], [2, 3]], "rows": 2, "columns": 2}, "values"),
        ({"values": 5, "rows": 1, "columns": 1}, "values"),
        ({"values": [0, 1, 2, 3], "rows": 0, "columns": 4}, "rows"),
        ({"values": [0, 1, 2, 3], "rows": -2, "columns": 4}, "rows"),
        ({"values": [0, 1, 2, 3], "rows": 2.0, "columns": 2}, "rows"),
        ({"values": [0, 1, 2, 3], "rows": 2, "columns": 0}, "columns"),
        ({"values": [0, 1, 2, 3], "rows": 2, "columns": True}, "columns"),
        ({"values": [0, 1, 2, 3, 4], "rows": 2, "columns": 2}, "values"),
        ({"values": [0, 1, 2], "rows": 2, "columns": 2}, "values"),
        ({"values": [0, 1, 2, 3], "rows": 2, "columns": 4}, "values"),
        ({"values": [[0]], "rows": 0, "columns": 1}, "values"),
        ({"values": [0], "rows": 0, "columns": 0}, "rows"),
        ({"values": [0], "rows": 1, "columns": 0}, "columns"),
    ],
)
def test_bad_arguments(op: str, kw: dict[str, object], what: str) -> None:
    with pytest.raises(ValueError, match=f"^{what}"):
        getattr(sf, op)(**kw)
