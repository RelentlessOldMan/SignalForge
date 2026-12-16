"""Barker codes (conventions: Barker codes; ADR 0913)."""

import numpy as np
import pytest

import signalforge as sf

LENGTHS = (2, 3, 4, 5, 7, 11, 13)


def test_table() -> None:
    assert sf.barker_code(2).tolist() == [1, -1]
    assert sf.barker_code(4).tolist() == [1, 1, -1, 1]
    assert sf.barker_code(7).tolist() == [1, 1, 1, -1, -1, 1, -1]
    assert sf.barker_code(13).tolist() == [1, 1, 1, 1, 1, -1, -1, 1, 1, -1, 1, -1, 1]
    assert sf.barker_code(13).dtype == np.float64


@pytest.mark.parametrize("n", LENGTHS)
def test_sidelobes_at_most_one(n: int) -> None:
    b = sf.barker_code(n)
    assert b.size == n
    assert set(b.tolist()) <= {-1.0, 1.0}
    c = np.correlate(b, b, "full")
    assert c[n - 1] == n
    assert np.abs(np.delete(c, n - 1)).max() == 1
    assert b[0] == 1


def test_odd_sidelobes_alternate() -> None:
    # for odd lengths the sidelobes are 0 at odd lags and all one sign at even lags
    for n in (3, 5, 7, 11, 13):
        b = sf.barker_code(n)
        c = np.correlate(b, b, "full")[n:]
        assert np.all(c[0::2] == 0)
        assert len(set(c[1::2].tolist())) == 1


def test_fresh_array() -> None:
    a = sf.barker_code(5)
    a[0] = 7
    assert sf.barker_code(5)[0] == 1


@pytest.mark.parametrize("n", [-1, 0, 1, 6, 8, 9, 10, 12, 14, 15, 2.0, True])
def test_bad_lengths(n: object) -> None:
    with pytest.raises(ValueError, match=r"^length"):
        sf.barker_code(n)  # type: ignore[arg-type]
