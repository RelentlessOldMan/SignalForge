"""Discrete wavelet transform, one level, periodic (ADR 0736)."""

from __future__ import annotations

import math

import numpy as np
import pytest

import signalforge as sf

S2, S3 = math.sqrt(2.0), math.sqrt(3.0)
DB2 = np.array([1 + S3, 3 + S3, 3 - S3, 1 - S3]) / (4 * S2)


def test_haar_by_hand() -> None:
    w = sf.dwt([1.0, 2.0, 3.0, 5.0], "haar")
    assert w.approximation == pytest.approx([3 / S2, 8 / S2], rel=1e-15)
    assert w.detail == pytest.approx([-1 / S2, -2 / S2], rel=1e-15)


def test_db2_of_an_impulse_wraps() -> None:
    # a_k = h_j where 2k + j = 0 mod 8: k = 0, j = 0 and k = 3, j = 2
    w = sf.dwt([1.0] + [0.0] * 7, "db2")
    assert w.approximation == pytest.approx([DB2[0], 0, 0, DB2[2]], abs=1e-16)
    assert w.detail == pytest.approx([DB2[3], 0, 0, DB2[1]], abs=1e-16)


def test_db2_detail_of_a_line_is_zero_away_from_the_wrap() -> None:
    x = 0.37 * np.arange(32) - 4.0
    d = sf.dwt(x, "db2").detail
    assert np.max(np.abs(d[:14])) < 1e-14
    assert abs(d[15]) > 1.0  # the wrap from 32 back to 0


@pytest.mark.parametrize("wavelet", ["haar", "db2"])
@pytest.mark.parametrize("n", [2, 4, 6, 10, 64])
def test_idwt_inverts_and_keeps_the_energy(wavelet: str, n: int) -> None:
    x = np.random.default_rng(n).normal(size=n)
    w = sf.dwt(x, wavelet)
    assert np.sum(w.approximation**2) + np.sum(w.detail**2) == pytest.approx(
        np.sum(x**2), rel=1e-14
    )
    assert sf.idwt(w.approximation, w.detail, wavelet) == pytest.approx(x, rel=1e-14, abs=1e-14)


@pytest.mark.parametrize("wavelet", ["haar", "db2"])
def test_a_power_of_two_scales_exactly(wavelet: str) -> None:
    x = np.random.default_rng(5).normal(size=12)
    w = sf.dwt(x, wavelet)
    y = sf.idwt(w.approximation, w.detail, wavelet)
    for k in (-1000, 1000):
        v = sf.dwt(np.ldexp(x, k), wavelet)
        assert np.array_equal(v.approximation, np.ldexp(w.approximation, k))
        assert np.array_equal(v.detail, np.ldexp(w.detail, k))
        z = sf.idwt(v.approximation, v.detail, wavelet)
        assert np.array_equal(z, np.ldexp(y, k))


def test_a_partial_sum_past_the_doubles_does_not_overflow() -> None:
    big = 1.7976931348623157e308
    with pytest.warns(RuntimeWarning, match="overflow"):
        w = sf.dwt([big, big, -big, big], "db2")
    want = big * float(DB2[0] + DB2[1] - DB2[2] + DB2[3])
    assert w.approximation[0] == pytest.approx(want, rel=1e-15)
    assert w.detail[0] == -np.inf  # -1.67 big, really past the doubles


@pytest.mark.parametrize(
    "samples",
    [[], [1.0], [1.0, 2.0, 3.0], [1.0, float("nan")], [1.0, float("inf")], [1j, 2.0]],
)
def test_dwt_rejects_bad_samples(samples: list[complex]) -> None:
    with pytest.raises(ValueError):
        sf.dwt(samples, "haar")


def test_rejects_an_unknown_wavelet() -> None:
    with pytest.raises(ValueError):
        sf.dwt([1.0, 2.0], "db3")
    with pytest.raises(ValueError):
        sf.idwt([1.0], [2.0], "Haar")


@pytest.mark.parametrize("wavelet", [None, 2, b"haar", np.array("haar")])
def test_rejects_a_wavelet_that_is_not_a_name(wavelet: object) -> None:
    # a 0-d array equals "haar" elementwise, truthy, so only the name check refuses it
    with pytest.raises(ValueError, match="name"):
        sf.dwt([1.0, 2.0], wavelet)  # type: ignore[arg-type]


@pytest.mark.parametrize(
    ("a", "d"),
    [
        ([], []),
        ([1.0], [1.0, 2.0]),
        ([1.0, 2.0], [1.0]),  # would broadcast
        ([float("nan")], [1.0]),
        ([1.0], [float("inf")]),
        ([1j], [1.0]),
    ],
)
def test_idwt_rejects_bad_coefficients(a: list[complex], d: list[complex]) -> None:
    with pytest.raises(ValueError):
        sf.idwt(a, d, "haar")
