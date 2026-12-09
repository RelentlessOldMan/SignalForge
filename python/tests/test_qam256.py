"""256-QAM map and demap (conventions: Bits and symbols, Soft demapping; ADR 0776)."""

from __future__ import annotations

import math

import numpy as np
import pytest

from signalforge import qam256_demap_hard, qam256_demap_llr, qam256_map

ALL = ((np.arange(256)[:, None] >> np.arange(7, -1, -1)) & 1).astype(np.uint8).reshape(-1)


def test_unit_energy_levels_and_round_trip() -> None:
    z = qam256_map(ALL)
    assert z.dtype == np.complex128 and z.size == 256
    assert np.mean(np.abs(z) ** 2) == pytest.approx(1.0, abs=1e-15)
    levels = np.round(z.real * math.sqrt(170)).astype(int)
    assert sorted(set(levels.tolist())) == list(range(-15, 16, 2))
    assert np.array_equal(qam256_demap_hard(z), ALL)


def test_gray_neighbours_differ_in_one_bit() -> None:
    z = qam256_map(ALL)
    labels = ALL.reshape(256, 8)
    d = 2 / math.sqrt(170)
    near = np.abs(np.abs(z[:, None] - z[None, :]) - d) < 1e-12
    assert near.sum() == 2 * 2 * 16 * 15  # 15 neighbouring pairs on each of 16 lines, both ways
    for a, b in zip(*np.nonzero(near), strict=True):
        assert np.sum(labels[a] != labels[b]) == 1


def test_hard_decision_is_the_nearest_point() -> None:
    rng = np.random.default_rng(8)
    y = 0.8 * (rng.standard_normal(2000) + 1j * rng.standard_normal(2000))
    points = qam256_map(ALL)
    d = np.abs(y[:, None] - points[None, :])
    order = np.sort(d, axis=1)
    clear = order[:, 1] - order[:, 0] > 1e-9  # off the decision boundaries
    nearest = ALL.reshape(256, 8)[np.argmin(d, axis=1)]
    assert clear.sum() > 1990
    got = qam256_demap_hard(y).reshape(-1, 8)
    assert np.array_equal(got[clear], nearest[clear])


def test_llr_sign_is_the_hard_decision_and_scales() -> None:
    rng = np.random.default_rng(4)
    y = 1.3 * (rng.standard_normal(500) + 1j * rng.standard_normal(500))
    llr = qam256_demap_llr(y, 0.1)
    assert llr.shape == (4000,)
    away = np.abs(llr) > 1e-9
    assert np.array_equal((llr < 0)[away], qam256_demap_hard(y)[away] == 1)
    np.testing.assert_allclose(qam256_demap_llr(y, 0.2), llr / 2, rtol=1e-15, atol=0)


def test_within_the_bound_of_the_exact_llr() -> None:
    rng = np.random.default_rng(9)
    n0 = 0.02
    y = 0.8 * (rng.standard_normal(300) + 1j * rng.standard_normal(300))
    points = qam256_map(ALL)
    metric = -(np.abs(y[:, None] - points[None, :]) ** 2) / n0
    labels = np.arange(256)
    exact = np.empty((y.size, 8))
    for i in range(8):
        one = ((labels >> (7 - i)) & 1) == 1
        exact[:, i] = np.logaddexp.reduce(metric[:, ~one], axis=1) - np.logaddexp.reduce(
            metric[:, one], axis=1
        )
    diff = np.abs(qam256_demap_llr(y, n0) - exact.reshape(-1))
    assert diff.max() <= math.log(128) + 1e-9


def test_threshold_ties_and_signed_zeros() -> None:
    t = [k / math.sqrt(170.0) for k in range(15)]
    got = qam256_demap_hard([complex(0.0, -0.0), complex(t[8], -t[14]), complex(-5e-324, t[4])])
    want = [0, 1, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 1, 0, 0, 0, 1, 1, 0, 0, 0, 1, 0, 1]
    assert got.tolist() == want
    assert qam256_demap_hard(np.zeros(0)).dtype == np.uint8


@pytest.mark.parametrize(
    "bad", [[0, 1, 1], [0, 1, 1, 0, 1, 0, 1, 2], [2, 1, 1, 0, 1, 0, 1, 0], [[0] * 8]]
)
def test_map_rejects(bad: object) -> None:
    with pytest.raises(ValueError):
        qam256_map(bad)  # type: ignore[arg-type]


@pytest.mark.parametrize(
    "call",
    [
        lambda: qam256_demap_hard([1, complex(math.nan, 0)]),
        lambda: qam256_demap_hard([complex(0, math.nan)]),
        lambda: qam256_demap_hard([[1.0]]),
        lambda: qam256_demap_llr([1j], 0.0),
        lambda: qam256_demap_llr([complex(math.inf, 0)], 1.0),
    ],
)
def test_demap_rejects(call: object) -> None:
    with pytest.raises(ValueError):
        call()  # type: ignore[operator]
