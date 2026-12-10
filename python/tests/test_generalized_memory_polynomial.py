"""Morgan's generalized memory polynomial (conventions: Channel, Amplifier models, Generalized
memory polynomial; ADR 0796)."""

from __future__ import annotations

import math
from typing import Any

import numpy as np
import pytest

import signalforge as sf

RNG = np.random.default_rng(796)


def cplx(*shape: int) -> Any:
    return RNG.normal(size=shape) + 1j * RNG.normal(size=shape)


def by_terms(x: Any, a: Any, b: Any = None, c: Any = None) -> Any:
    """Each term on its own with a library power, straight from the definition."""
    n = len(x)

    def at(i: int) -> complex:
        return complex(x[i]) if 0 <= i < n else 0j

    y = []
    for t in range(n):
        s = sum(
            a[k][q] * at(t - q) * abs(at(t - q)) ** k
            for k in range(len(a))
            for q in range(len(a[0]))
        )
        for table, sign in ((b, 1), (c, -1)):
            if table is None:
                continue
            for k in range(len(table)):
                for q in range(len(table[0])):
                    for m in range(len(table[0][0])):
                        s += table[k][q][m] * at(t - q) * abs(at(t - q - sign * (m + 1))) ** (k + 1)
        y.append(s)
    return np.array(y)


def test_no_cross_terms_is_the_memory_polynomial_exactly() -> None:
    x, a = cplx(40), cplx(3, 4)
    assert sf.generalized_memory_polynomial(x, a).tolist() == sf.memory_polynomial(x, a).tolist()


@pytest.mark.parametrize("seed", range(6))
def test_against_each_term_on_its_own(seed: int) -> None:
    rng = np.random.default_rng(seed)
    shape = tuple(int(v) for v in rng.integers(1, 4, size=3))
    x = rng.normal(size=25) + 1j * rng.normal(size=25)
    a = rng.normal(size=(2, 3)) + 1j * rng.normal(size=(2, 3))
    b = 0.1 * (rng.normal(size=shape) + 1j * rng.normal(size=shape))
    c = 0.1 * (rng.normal(size=shape[::-1]) + 1j * rng.normal(size=shape[::-1]))
    for lag, lead in ((b, None), (None, c), (b, c)):
        got = sf.generalized_memory_polynomial(x, a, lag, lead)
        np.testing.assert_allclose(got, by_terms(x, a, lag, lead), rtol=1e-12, atol=1e-12)


def test_by_hand() -> None:
    x = [1 + 2j, -3, 0.5j, 2 - 1j]
    r5 = math.sqrt(5)
    # x[n] + x[n] |x[n-1]|
    lag = sf.generalized_memory_polynomial(x, [[1]], [[[1]]])
    np.testing.assert_allclose(lag, [1 + 2j, -3 - 3 * r5, 2j, 3 - 1.5j], rtol=1e-15, atol=0)
    # x[n] + x[n] |x[n+1]|, the sample after the record 0
    lead = sf.generalized_memory_polynomial(x, [[1]], None, [[[1]]])
    np.testing.assert_allclose(lead, [4 + 8j, -4.5, 0.5j * (1 + r5), 2 - 1j], rtol=1e-15, atol=0)
    # 2j x[n] |x[n+1]|^2: row 1 is the power 2
    sq = sf.generalized_memory_polynomial(x, [[0]], None, [[[0j]], [[2j]]])
    np.testing.assert_allclose(sq, [18j * (1 + 2j), -1.5j, -5, 0], rtol=1e-15, atol=0)
    # 0.5 x[n-1] |x[n-3]|: column 1 is the delay 1, the last index 1 the shift 2
    sh = sf.generalized_memory_polynomial(x, [[0]], [[[0.0, 0.0], [0.0, 0.5]]])
    np.testing.assert_allclose(sh, [0, 0, 0, 0.25j * r5], rtol=1e-15, atol=0)


def test_lagging_terms_are_causal_and_leading_ones_look_m_ahead() -> None:
    x, a = cplx(30), cplx(2, 2)
    b, c = cplx(2, 3, 2), cplx(2, 3, 4)
    x2 = x.copy()
    x2[17] += 0.5
    lag = sf.generalized_memory_polynomial(x2, a, b) - sf.generalized_memory_polynomial(x, a, b)
    assert np.all(lag[:17] == 0) and lag[17] != 0
    lead = sf.generalized_memory_polynomial(x2, a, None, c) - sf.generalized_memory_polynomial(
        x, a, None, c
    )
    assert np.all(lead[:13] == 0) and lead[13] != 0  # four shifts reach 4 samples ahead


def test_linear_in_the_coefficients() -> None:
    x, a = cplx(20), cplx(2, 2)
    b1, b2, c = cplx(2, 2, 2), cplx(2, 2, 2), cplx(1, 2, 3)
    one = sf.generalized_memory_polynomial(x, a, b1, c)
    two = sf.generalized_memory_polynomial(x, a, b2, c)
    both = sf.generalized_memory_polynomial(x, a, b1 + b2, c)
    base = sf.generalized_memory_polynomial(x, a, None, c)
    np.testing.assert_allclose(both, one + two - base, rtol=1e-12, atol=1e-12)


def test_real_one_and_no_samples() -> None:
    y = sf.generalized_memory_polynomial([2.0, -1.0], [[1]], [[[0.5]]], [[[0.25]]])
    np.testing.assert_allclose(y, [2 + 2 * 0.25, -1 - 1 * 0.5 * 2], rtol=1e-15, atol=0)
    assert sf.generalized_memory_polynomial([0.6 - 0.8j], [[1, 1]], [[[1]]], [[[1]]]).tolist() == [
        0.6 - 0.8j
    ]
    out = sf.generalized_memory_polynomial([], [[1]], [[[1]]], [[[1]]])
    assert out.size == 0 and out.dtype == np.complex128


@pytest.mark.parametrize(
    ("aligned", "lagging", "leading", "match"),
    [
        ([], None, None, "^aligned must be 2-D"),
        ([1], None, None, "^aligned must be 2-D"),
        ([[1, math.inf]], None, None, "^aligned must be finite"),
        ([[1], [1, 2]], None, None, "^aligned must be a table"),
        ([[1]], [], None, "^lagging must be 3-D"),
        ([[1]], [[1]], None, "^lagging must be 3-D"),
        ([[1]], [[[[1]]]], None, "^lagging must be 3-D"),
        ([[1]], [[[]]], None, "^lagging must be 3-D"),
        ([[1]], [[[1], [1, 2]]], None, "^lagging must be a table"),
        ([[1]], [[[complex(0, math.nan)]]], None, "^lagging must be finite"),
        ([[1]], [[["a"]]], None, "^lagging must be"),
        ([[1]], [[[True]]], None, "^lagging must be"),
        ([[1]], None, [[1]], "^leading must be 3-D"),
        ([[1]], None, [[[1]], [[1], [1]]], "^leading must be a table"),
        ([[1]], None, [[[-math.inf]]], "^leading must be finite"),
        ([[1]], [[[1]]], [[[math.inf]]], "^leading must be finite"),
    ],
)
def test_rejected(aligned: Any, lagging: Any, leading: Any, match: str) -> None:
    with pytest.raises(ValueError, match=match):
        sf.generalized_memory_polynomial([1.0, 0.5j], aligned, lagging, leading)


def test_the_memory_polynomial_still_names_its_coefficients() -> None:
    with pytest.raises(ValueError, match=r"^coefficients must be finite"):
        sf.memory_polynomial([1.0], [[math.nan]])
    with pytest.raises(ValueError, match=r"^coefficients must be 2-D"):
        sf.memory_polynomial([1.0], [1])
