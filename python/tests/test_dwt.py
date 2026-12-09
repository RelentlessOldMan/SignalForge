"""Discrete wavelet transform, periodic, one level and multilevel (ADRs 0736 and 0741), the
stationary wavelet transform in one and two dimensions (ADRs 0757 and 0762), the packet
transform (ADR 0759) and the two-dimensional transform, one level and multilevel (ADRs 0760 and
0761)."""

from __future__ import annotations

import contextlib
import math
import warnings
from collections.abc import Iterator

import numpy as np
import pytest

import signalforge as sf


@contextlib.contextmanager
def _no_warning() -> Iterator[None]:
    # past the doubles is +-inf without NumPy's overflow warning (ADRs 0685 and 0766)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        yield


S2, S3 = math.sqrt(2.0), math.sqrt(3.0)
DB2 = np.array([1 + S3, 3 + S3, 3 - S3, 1 - S3]) / (4 * S2)

WAVELETS = ["haar", "db2", "db3", "db4", "db5", "db6", "db7", "db8", "db9", "db10"]


def test_haar_by_hand() -> None:
    w = sf.dwt([1.0, 2.0, 3.0, 5.0], "haar")
    assert w.approximation == pytest.approx([3 / S2, 8 / S2], rel=1e-15, abs=0)
    assert w.detail == pytest.approx([-1 / S2, -2 / S2], rel=1e-15, abs=0)


def test_db2_of_an_impulse_wraps() -> None:
    # a_k = h_j where 2k + j = 0 mod 8: k = 0, j = 0 and k = 3, j = 2
    w = sf.dwt([1.0] + [0.0] * 7, "db2")
    assert w.approximation == pytest.approx([DB2[0], 0, 0, DB2[2]], abs=1e-16)
    assert w.detail == pytest.approx([DB2[3], 0, 0, DB2[1]], abs=1e-16)


@pytest.mark.parametrize("n", range(2, 11))
def test_daubechies_n_has_n_vanishing_moments(n: int) -> None:
    # the detail of a polynomial of degree n - 1 is 0 where the filter does not wrap; of degree n
    # it is not (ADR 0756)
    t = (np.arange(64) - 32.0) / 32.0
    unwrapped = (64 - 2 * n) // 2 + 1  # k with 2k + 2n - 1 < 64
    for p in range(n):
        d = sf.dwt(t**p, f"db{n}").detail
        assert np.max(np.abs(d[:unwrapped])) < 1e-13
    assert np.max(np.abs(sf.dwt(t**n, f"db{n}").detail[:unwrapped])) > 1e-9


def test_db2_detail_of_a_line_is_zero_away_from_the_wrap() -> None:
    x = 0.37 * np.arange(32) - 4.0
    d = sf.dwt(x, "db2").detail
    assert np.max(np.abs(d[:14])) < 1e-14
    assert abs(d[15]) > 1.0  # the wrap from 32 back to 0


@pytest.mark.parametrize("wavelet", WAVELETS)
@pytest.mark.parametrize("n", [2, 4, 6, 10, 64])
def test_idwt_inverts_and_keeps_the_energy(wavelet: str, n: int) -> None:
    x = np.random.default_rng(n).normal(size=n)
    w = sf.dwt(x, wavelet)
    assert np.sum(w.approximation**2) + np.sum(w.detail**2) == pytest.approx(
        np.sum(x**2), rel=1e-14, abs=0
    )
    assert sf.idwt(w.approximation, w.detail, wavelet) == pytest.approx(x, rel=1e-14, abs=1e-14)


@pytest.mark.parametrize("wavelet", WAVELETS)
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
    with _no_warning():
        w = sf.dwt([big, big, -big, big], "db2")
    want = big * float(DB2[0] + DB2[1] - DB2[2] + DB2[3])
    assert w.approximation[0] == pytest.approx(want, rel=1e-15, abs=0)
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
        sf.dwt([1.0, 2.0], "db11")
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


RNG_X = np.random.default_rng(741).standard_normal(64)


@pytest.mark.parametrize("wavelet", ["haar", "db2"])
@pytest.mark.parametrize("levels", [1, 2, 3, 6])
def test_multilevel_is_dwt_level_by_level(wavelet: str, levels: int) -> None:
    out = sf.dwt_multilevel(RNG_X, wavelet, levels)
    assert len(out) == levels + 1
    a = RNG_X
    ds: list[np.ndarray] = []
    for _ in range(levels):
        t = sf.dwt(a, wavelet)
        a = t.approximation
        ds.insert(0, t.detail)
    for got, want in zip(out, [a, *ds], strict=True):
        np.testing.assert_array_equal(got, want)  # each level is dwt exactly


@pytest.mark.parametrize("wavelet", ["haar", "db2"])
@pytest.mark.parametrize("levels", [1, 2, 6])
def test_multilevel_inverse_brings_the_samples_back(wavelet: str, levels: int) -> None:
    c = sf.dwt_multilevel(RNG_X, wavelet, levels)
    np.testing.assert_allclose(sf.idwt_multilevel(c, wavelet), RNG_X, rtol=0, atol=1e-14)
    # each step is idwt exactly
    a = c[0]
    for d in c[1:]:
        a = sf.idwt(a, d, wavelet)
    np.testing.assert_array_equal(sf.idwt_multilevel(c, wavelet), a)


def test_multilevel_keeps_energy() -> None:
    c = sf.dwt_multilevel(RNG_X, "db2", 4)
    assert sum(float(np.sum(v**2)) for v in c) == pytest.approx(
        float(np.sum(RNG_X**2)), rel=1e-14, abs=0
    )


@pytest.mark.parametrize("levels", [0, -1, 1.0, 2.5, True, None, "2"])
def test_multilevel_rejects_bad_levels(levels: object) -> None:
    with pytest.raises(ValueError, match="levels"):
        sf.dwt_multilevel([1.0, 2.0, 3.0, 4.0], "haar", levels)  # type: ignore[arg-type]


@pytest.mark.parametrize(
    ("x", "levels"), [([1.0, 2.0], 2), (list(range(12)), 3), ([1.0, 2.0, 3.0], 1)]
)
def test_multilevel_rejects_a_length_not_divisible(x: list[float], levels: int) -> None:
    # without its own check a later level's dwt would refuse an odd length, less clearly
    with pytest.raises(ValueError, match="divisible by 2"):
        sf.dwt_multilevel(x, "haar", levels)


@pytest.mark.parametrize("levels", [63, 2**63, 10**30, np.uint64(2**64 - 1)])
def test_multilevel_rejects_huge_levels(levels: int) -> None:
    # without the guard 1 << levels raises OverflowError or MemoryError, not ValueError
    with pytest.raises(ValueError, match="divisible by 2"):
        sf.dwt_multilevel([1.0, 2.0, 3.0, 4.0], "haar", levels)


def test_multilevel_returns_an_intermediate_detail_past_the_doubles() -> None:
    # only an approximation feeds the next level, so only it is refused; d_1 is past the
    # doubles, as one dwt gives it, and a_2, d_2 fit
    big = np.finfo(float).max
    with _no_warning():
        a2, d2, d1 = sf.dwt_multilevel([big, -big, big, -big], "db2", 2)
    assert np.isfinite(a2[0]) and np.isfinite(d2[0])
    assert list(d1) == [np.inf, np.inf]


def test_multilevel_rounds_subnormal_levels_once() -> None:
    # haar of 7 ulps of the smallest subnormal, 3 levels: a_3 = 7/(2 sqrt2) = 2.47 ulps rounds
    # to 2; rounding each level to the subnormals gives 4.95 -> 5, 3.54 -> 4, 2.83 -> 3
    tiny = 5e-324
    assert sf.dwt_multilevel([7 * tiny] + [0.0] * 7, "haar", 3)[0][0] == 2 * tiny
    # the inverse likewise: each sample 7/(2 sqrt2) ulps
    x = sf.idwt_multilevel([[7 * tiny], [0.0], [0.0] * 2, [0.0] * 4], "haar")
    assert list(x) == [2 * tiny] * 8


def test_multilevel_rejects_empty_samples() -> None:
    with pytest.raises(ValueError, match="empty"):
        sf.dwt_multilevel([], "haar", 1)


def test_multilevel_refuses_an_intermediate_level_past_the_doubles() -> None:
    big = 0.9 * np.finfo(float).max
    with pytest.raises(ValueError, match="past the doubles"):
        sf.dwt_multilevel([big] * 4, "haar", 2)
    with pytest.raises(ValueError, match="past the doubles"):
        sf.idwt_multilevel([[big], [big], [0.0, 0.0]], "haar")
    # the last level may be past the doubles, as one dwt or idwt may
    with _no_warning():
        assert sf.dwt_multilevel([big] * 4, "haar", 1)[0][0] == np.inf
    with _no_warning():
        assert sf.idwt_multilevel([[big], [big]], "haar")[0] == np.inf


@pytest.mark.parametrize(
    "c",
    [
        [],
        [[1.0]],
        [[1.0], [2.0, 3.0]],
        [[1.0], [2.0], [3.0, 4.0, 5.0]],
        [[1.0], [2.0], [3.0, 4.0], [5.0, 6.0]],
        [[], []],
        [[1.0], [2.0], [3.0, np.nan]],
        [[1.0], [2.0], [3.0, 1j]],
        [[[1.0]], [[2.0]]],
    ],
)
def test_idwt_multilevel_rejects_bad_coefficients(c: list[list[complex]]) -> None:
    with pytest.raises(ValueError):
        sf.idwt_multilevel(c, "haar")


@pytest.mark.parametrize(
    ("c", "message"),
    [
        ([[1.0], [2.0, 3.0], [4.0, 5.0, 6.0, 7.0]], "first two"),
        ([[1.0], [2.0], [3.0, 4.0, 5.0]], "twice"),
        ([[1.0], [2.0], [3.0, 4.0], [5.0, 6.0]], "twice"),
    ],
)
def test_idwt_multilevel_names_the_bad_length(c: list[list[float]], message: str) -> None:
    # without these checks idwt would refuse the lengths, but not say which array
    with pytest.raises(ValueError, match=message):
        sf.idwt_multilevel(c, "haar")


def test_multilevel_rejects_an_unknown_wavelet() -> None:
    with pytest.raises(ValueError):
        sf.dwt_multilevel([1.0, 2.0], "db11", 1)
    with pytest.raises(ValueError):
        sf.idwt_multilevel([[1.0], [2.0]], "db11")


# Stationary wavelet transform (ADR 0757)


@pytest.mark.parametrize("wavelet", WAVELETS)
@pytest.mark.parametrize("levels", [1, 2, 4])
def test_iswt_inverts_swt(wavelet: str, levels: int) -> None:
    c = sf.swt(RNG_X, wavelet, levels)
    assert len(c) == levels + 1 and all(v.size == RNG_X.size for v in c)
    np.testing.assert_allclose(sf.iswt(c, wavelet), RNG_X, rtol=0, atol=1e-14)


@pytest.mark.parametrize("wavelet", WAVELETS)
def test_swt_keeps_the_weighted_energy(wavelet: str) -> None:
    # each level doubles the energy, |a_l|^2 + |d_l|^2 = 2 |a_(l-1)|^2, as H^T H + G^T G = 2I
    c = sf.swt(RNG_X, wavelet, 3)
    e = float(np.sum(c[0] ** 2)) / 8 + sum(
        float(np.sum(d**2)) / 2 ** (3 - i) for i, d in enumerate(c[1:])
    )
    assert e == pytest.approx(float(np.sum(RNG_X**2)), rel=1e-14, abs=0)


@pytest.mark.parametrize("wavelet", ["haar", "db2", "db7"])
def test_swt_is_shift_invariant(wavelet: str) -> None:
    # every coefficient is the same sum in the same order, so a shift moves them exactly
    c = sf.swt(RNG_X, wavelet, 3)
    for got, want in zip(sf.swt(np.roll(RNG_X, 5), wavelet, 3), c, strict=True):
        np.testing.assert_array_equal(got, np.roll(want, 5))


@pytest.mark.parametrize("wavelet", ["haar", "db2", "db10"])
def test_swt_first_level_at_even_indices_is_dwt(wavelet: str) -> None:
    a, d = sf.swt(RNG_X, wavelet, 1)
    w = sf.dwt(RNG_X, wavelet)
    np.testing.assert_allclose(a[::2], w.approximation, rtol=0, atol=1e-15)
    np.testing.assert_allclose(d[::2], w.detail, rtol=0, atol=1e-15)


def test_swt_second_level_uses_step_two() -> None:
    # haar at step 2: a_2[k] = (a_1[k] + a_1[k+2])/sqrt2, with a_1[k] = (x_k + x_(k+1))/sqrt2
    x = np.array([1.0, 2.0, 4.0, 8.0])
    a2, d2, _ = sf.swt(x, "haar", 2)
    assert a2 == pytest.approx([15 / 2, 15 / 2, 15 / 2, 15 / 2], rel=1e-15, abs=0)
    assert d2 == pytest.approx(
        [(3 - 12) / 2, (6 - 9) / 2, (12 - 3) / 2, (9 - 6) / 2], rel=1e-15, abs=0
    )


@pytest.mark.parametrize("levels", [0, -1, 1.0, True, None, "2", 63, 2**63])
def test_swt_rejects_bad_levels(levels: object) -> None:
    with pytest.raises(ValueError, match="levels"):
        sf.swt([1.0, 2.0, 3.0, 4.0], "haar", levels)  # type: ignore[arg-type]


@pytest.mark.parametrize("x", [[], [1.0, 2.0, 3.0], [1.0, np.nan, 3.0, 4.0], [1j, 2.0, 3.0, 4.0]])
def test_swt_rejects_bad_samples(x: list[complex]) -> None:
    with pytest.raises(ValueError):
        sf.swt(x, "haar", 2)


@pytest.mark.parametrize(
    "c",
    [
        [],
        [[1.0, 2.0]],
        [[1.0, 2.0], [3.0]],
        [[], []],
        [[1.0, 2.0], [3.0, 4.0], [5.0, 6.0]],
        [[1.0, np.nan], [3.0, 4.0]],
        "ab",
    ],
)
def test_iswt_rejects_bad_coefficients(c: list[list[float]]) -> None:
    with pytest.raises(ValueError):
        sf.iswt(c, "haar")


def test_swt_refuses_an_intermediate_level_past_the_doubles() -> None:
    big = 0.9 * np.finfo(float).max
    with pytest.raises(ValueError, match="past the doubles"):
        sf.swt([big] * 4, "haar", 2)
    with pytest.raises(ValueError, match="past the doubles"):
        # at step 2, x_0 = (a_0 + a_2 + d_0 - d_2)/(2 sqrt2) = 4 big/(2 sqrt2)
        sf.iswt([[big] * 4, [big, big, -big, -big], [0.0] * 4], "haar")
    with _no_warning():
        assert sf.swt([big] * 4, "haar", 1)[0][0] == np.inf


def test_swt_rounds_subnormal_levels_once() -> None:
    # haar of 7 ulps of the smallest subnormal at sample 0, 3 levels: a_3[0] = 7/(2 sqrt2) = 2.47
    # ulps rounds to 2 (each level rounded would give 5, 4, 3)
    tiny = 5e-324
    assert sf.swt([7 * tiny] + [0.0] * 7, "haar", 3)[0][0] == 2 * tiny


# Wavelet packet transform (ADR 0759)


def _gray(p: int) -> int:
    return p ^ (p >> 1)


@pytest.mark.parametrize("wavelet", ["haar", "db2", "db5", "db10"])
@pytest.mark.parametrize("levels", [1, 2, 4])
@pytest.mark.parametrize("order", ["natural", "frequency"])
def test_iwpt_inverts_wpt(wavelet: str, levels: int, order: str) -> None:
    c = sf.wpt(RNG_X, wavelet, levels, order=order)
    assert len(c) == 2**levels and all(v.size == RNG_X.size >> levels for v in c)
    np.testing.assert_allclose(sf.iwpt(c, wavelet, order=order), RNG_X, rtol=0, atol=1e-14)


@pytest.mark.parametrize("wavelet", ["haar", "db4", "db10"])
def test_wpt_keeps_the_energy(wavelet: str) -> None:
    c = sf.wpt(RNG_X, wavelet, 3)
    e = sum(float(np.sum(v**2)) for v in c)
    assert e == pytest.approx(float(np.sum(RNG_X**2)), rel=1e-14, abs=0)


@pytest.mark.parametrize("wavelet", ["haar", "db3", "db8"])
def test_wpt_splits_every_node_by_dwt(wavelet: str) -> None:
    # level 3's nodes 2n and 2n + 1 are dwt of level 2's node n, the same sums in the same order
    upper, lower = sf.wpt(RNG_X, wavelet, 2), sf.wpt(RNG_X, wavelet, 3)
    for n, v in enumerate(upper):
        t = sf.dwt(v, wavelet)
        np.testing.assert_array_equal(lower[2 * n], t.approximation)
        np.testing.assert_array_equal(lower[2 * n + 1], t.detail)


@pytest.mark.parametrize("wavelet", ["haar", "db2", "db7"])
def test_wpt_first_nodes_are_the_multilevel_coarsest(wavelet: str) -> None:
    c = sf.wpt(RNG_X, wavelet, 4)
    m = sf.dwt_multilevel(RNG_X, wavelet, 4)
    np.testing.assert_array_equal(c[0], m[0])
    np.testing.assert_array_equal(c[1], m[1])


def test_wpt_frequency_order_is_the_gray_code_of_natural() -> None:
    natural = sf.wpt(RNG_X, "db4", 4)
    frequency = sf.wpt(RNG_X, "db4", 4, order="frequency")
    for p, v in enumerate(frequency):
        np.testing.assert_array_equal(v, natural[_gray(p)])


@pytest.mark.parametrize("band", range(8))
def test_wpt_frequency_order_puts_a_tone_in_its_band(band: int) -> None:
    # band b of 8 covers (b, b + 1)/16 cycles a sample; a tone at its centre lands there, at
    # least 0.96 of it except bands 3 and 4, which share 0.19 across a quarter of the rate
    n = np.arange(512)
    x = np.cos(2 * np.pi * (band + 0.5) / 16 * n + 0.3)
    e = np.array([float(np.sum(v**2)) for v in sf.wpt(x, "db10", 3, order="frequency")])
    assert int(np.argmax(e)) == band and e[band] > 0.75 * e.sum()


@pytest.mark.parametrize("levels", [0, -1, 1.0, True, None, "2", 3, 63, 2**63])
def test_wpt_rejects_bad_levels(levels: object) -> None:
    with pytest.raises(ValueError, match="levels"):
        sf.wpt([1.0, 2.0, 3.0, 4.0], "haar", levels)  # type: ignore[arg-type]


@pytest.mark.parametrize("x", [[], [1.0, 2.0, 3.0], [1.0, np.nan, 3.0, 4.0], [1j, 2.0, 3.0, 4.0]])
def test_wpt_rejects_bad_samples(x: list[complex]) -> None:
    with pytest.raises(ValueError):
        sf.wpt(x, "haar", 2)


@pytest.mark.parametrize("order", ["", "Natural", "sequency", None, 1, b"natural"])
def test_wpt_rejects_an_unknown_order(order: object) -> None:
    with pytest.raises(ValueError, match="order"):
        sf.wpt([1.0, 2.0, 3.0, 4.0], "haar", 2, order=order)  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="order"):
        sf.iwpt([[1.0], [2.0]], "haar", order=order)  # type: ignore[arg-type]


@pytest.mark.parametrize(
    "c",
    [
        [],
        [[1.0, 2.0]],
        [[1.0], [2.0], [3.0]],
        [[1.0]] * 6,
        [[1.0], [2.0, 3.0]],
        [[], []],
        [[1.0], [np.nan]],
        "ab",
    ],
)
def test_iwpt_rejects_bad_coefficients(c: list[list[float]]) -> None:
    with pytest.raises(ValueError):
        sf.iwpt(c, "haar")


def test_wpt_refuses_an_intermediate_node_past_the_doubles() -> None:
    big = 0.9 * np.finfo(float).max
    with pytest.raises(ValueError, match="past the doubles"):
        sf.wpt([big] * 4, "haar", 2)
    with pytest.raises(ValueError, match="past the doubles"):
        # the detail node d = 2 big/sqrt2 is split too
        sf.wpt([big, -big, big, -big], "haar", 2)
    with pytest.raises(ValueError, match="past the doubles"):
        sf.iwpt([[0.0], [0.0], [big / 0.9], [big / 0.9]], "haar")
    with _no_warning():
        assert sf.wpt([big, -big], "haar", 1)[1][0] == np.inf


def test_wpt_rounds_subnormal_levels_once() -> None:
    # haar of 7 ulps of the smallest subnormal at sample 0, 3 levels: node 0 = 7/(2 sqrt2) = 2.47
    # ulps rounds to 2 (each level rounded would give 5, 4, 3)
    tiny = 5e-324
    assert sf.wpt([7 * tiny] + [0.0] * 7, "haar", 3)[0][0] == 2 * tiny


def _parts(w: sf.Dwt2) -> list[np.ndarray]:
    return [w.approximation, w.horizontal, w.vertical, w.diagonal]


@pytest.mark.parametrize("wavelet", WAVELETS)
def test_idwt2_inverts_dwt2(wavelet: str) -> None:
    x = np.random.default_rng(31).standard_normal((8, 12))
    aa, ha, av, hd = _parts(sf.dwt2(x, wavelet))
    assert sf.idwt2(aa, ha, av, hd, wavelet) == pytest.approx(x, abs=2e-14)


@pytest.mark.parametrize("wavelet", WAVELETS)
def test_dwt2_keeps_the_energy(wavelet: str) -> None:
    x = np.random.default_rng(32).standard_normal((6, 10))
    e = sum(float(np.sum(v**2)) for v in _parts(sf.dwt2(x, wavelet)))
    assert e == pytest.approx(float(np.sum(x**2)), rel=1e-13, abs=0)


@pytest.mark.parametrize("wavelet", WAVELETS)
def test_dwt2_is_dwt_along_rows_then_columns(wavelet: str) -> None:
    x = np.random.default_rng(33).standard_normal((10, 6))
    rows = [sf.dwt(r, wavelet) for r in x]
    parts = []
    for m in (np.array([t.approximation for t in rows]), np.array([t.detail for t in rows])):
        cols = [sf.dwt(c, wavelet) for c in m.T]
        parts += [np.array([t.approximation for t in cols]).T, np.array([t.detail for t in cols]).T]
    aa, ha, av, hd = parts
    w = sf.dwt2(x, wavelet)
    for got, want in zip(_parts(w), (aa, ha, av, hd), strict=True):
        assert np.array_equal(got, want)


def test_dwt2_of_an_outer_product_names_the_details() -> None:
    # x = u v^T: approximation a_u a_v^T, horizontal (high down the columns) d_u a_v^T, vertical
    # a_u d_v^T, diagonal d_u d_v^T
    rng = np.random.default_rng(34)
    u, v = rng.standard_normal(8), rng.standard_normal(6)
    wu, wv = sf.dwt(u, "db3"), sf.dwt(v, "db3")
    w = sf.dwt2(np.outer(u, v), "db3")
    assert w.approximation == pytest.approx(np.outer(wu.approximation, wv.approximation), abs=1e-14)
    assert w.horizontal == pytest.approx(np.outer(wu.detail, wv.approximation), abs=1e-14)
    assert w.vertical == pytest.approx(np.outer(wu.approximation, wv.detail), abs=1e-14)
    assert w.diagonal == pytest.approx(np.outer(wu.detail, wv.detail), abs=1e-14)


@pytest.mark.parametrize(
    "x",
    [
        [[1.0, 2.0]] * 3,
        [[1.0, 2.0, 3.0]] * 2,
        [1.0, 2.0, 3.0, 4.0],
        [[[1.0, 2.0], [3.0, 4.0]]] * 2,
        [],
        [[], []],
        [[1.0, 2.0], [3.0]],
        [[1.0, np.nan], [3.0, 4.0]],
        [[1.0, 2.0], [3.0, 4j]],
        [["a", "b"], ["c", "d"]],
    ],
)
def test_dwt2_rejects_bad_samples(x: object) -> None:
    with pytest.raises(ValueError):
        sf.dwt2(x, "haar")  # type: ignore[arg-type]


@pytest.mark.parametrize(
    "c",
    [
        ([[1.0]], [[2.0]], [[3.0]], [[4.0, 5.0]]),
        ([[1.0]], [[2.0]], [[3.0], [3.0]], [[4.0]]),
        ([], [], [], []),
        ([1.0], [2.0], [3.0], [4.0]),
        ([[1.0]], [[np.inf]], [[3.0]], [[4.0]]),
        ([[1.0], [1.0, 2.0]], [[2.0]], [[3.0]], [[4.0]]),
    ],
)
def test_idwt2_rejects_bad_coefficients(c: tuple[object, ...]) -> None:
    with pytest.raises(ValueError):
        sf.idwt2(c[0], c[1], c[2], c[3], "haar")  # type: ignore[arg-type]
    with pytest.raises(ValueError):
        sf.idwt2([[1.0]], [[2.0]], [[3.0]], [[4.0]], "db11")


def test_dwt2_scales_near_the_largest_double() -> None:
    big = np.finfo(float).max
    w = sf.dwt2([[0.4 * big] * 2] * 2, "haar")
    assert w.approximation[0][0] == pytest.approx(0.8 * big, rel=1e-15, abs=0)
    y = sf.idwt2([[0.8 * big]], [[0.0]], [[0.0]], [[0.0]], "haar")
    assert y == pytest.approx(np.full((2, 2), 0.4 * big), rel=1e-15, abs=0)
    with _no_warning():
        assert sf.dwt2([[0.6 * big] * 2] * 2, "haar").approximation[0][0] == np.inf


def test_dwt2_rounds_subnormals_once() -> None:
    # haar of [[5, 0], [5, 0]] ulps of the smallest subnormal: approximation and vertical 10/2 = 5
    # ulps exactly; rounding each pass gives 5/sqrt2 = 3.54 -> 4, then 8/sqrt2 = 5.66 -> 6
    tiny = 5e-324
    w = sf.dwt2([[5 * tiny, 0.0], [5 * tiny, 0.0]], "haar")
    assert w.approximation[0][0] == 5 * tiny
    assert w.vertical[0][0] == 5 * tiny
    assert w.horizontal[0][0] == 0.0
    assert w.diagonal[0][0] == 0.0


def test_dwt2_partial_sums_past_the_doubles_are_not_lost() -> None:
    # t p q^T with db10, q the signs of the taps, p the same for 5 rows and opposite after: down
    # column 0 the partial sums reach 1.71 sum|h| t > the largest double, the sum 0.89 sum|h| t
    h = sf.dsp._wavelet_filters("db10")[0]
    q = np.sign(h)
    p = np.where(np.arange(20) < 5, q, -q)
    t = 0.99 * 2.0**1022
    w = sf.dwt2(np.outer(t * p, q), "db10")
    want = sf.dwt(t * p, "db10").approximation[0] * sf.dwt(q, "db10").approximation[0]
    assert w.approximation[0][0] == pytest.approx(want, rel=1e-14, abs=0)


def test_idwt2_names_a_shape_mismatch() -> None:
    with pytest.raises(ValueError, match="same shape"):
        sf.idwt2([[1.0, 2.0]], [[2.0, 1.0]], [[3.0, 1.0]], [[4.0]], "haar")


def _multi(w: sf.Dwt2Multilevel) -> list[np.ndarray]:
    return [w.approximation, *w.horizontal, *w.vertical, *w.diagonal]


@pytest.mark.parametrize("wavelet", WAVELETS)
def test_idwt2_multilevel_inverts(wavelet: str) -> None:
    x = np.random.default_rng(41).standard_normal((16, 24))
    w = sf.dwt2_multilevel(x, wavelet, 3)
    y = sf.idwt2_multilevel(w.approximation, w.horizontal, w.vertical, w.diagonal, wavelet)
    assert y == pytest.approx(x, abs=4e-14)


@pytest.mark.parametrize("wavelet", WAVELETS)
def test_dwt2_multilevel_keeps_the_energy(wavelet: str) -> None:
    x = np.random.default_rng(42).standard_normal((8, 16))
    e = sum(float(np.sum(v**2)) for v in _multi(sf.dwt2_multilevel(x, wavelet, 3)))
    assert e == pytest.approx(float(np.sum(x**2)), rel=1e-13, abs=0)


@pytest.mark.parametrize("wavelet", WAVELETS)
def test_dwt2_multilevel_is_dwt2_level_by_level(wavelet: str) -> None:
    x = np.random.default_rng(43).standard_normal((16, 8))
    x[0][0] = 1.5  # the top at least 1, so nothing is scaled
    w = sf.dwt2_multilevel(x, wavelet, 3)
    a = x
    for level in range(3):
        t = sf.dwt2(a, wavelet)
        assert np.array_equal(w.horizontal[2 - level], t.horizontal)
        assert np.array_equal(w.vertical[2 - level], t.vertical)
        assert np.array_equal(w.diagonal[2 - level], t.diagonal)
        a = t.approximation
    assert np.array_equal(w.approximation, a)


def test_dwt2_multilevel_shapes_coarsest_first() -> None:
    w = sf.dwt2_multilevel(np.ones((8, 16)), "db2", 3)
    assert w.approximation.shape == (1, 2)
    for m in (w.horizontal, w.vertical, w.diagonal):
        assert [v.shape for v in m] == [(1, 2), (2, 4), (4, 8)]


@pytest.mark.parametrize("levels", [0, -1, True, 1.0, 63])
def test_dwt2_multilevel_rejects_bad_levels(levels: object) -> None:
    with pytest.raises(ValueError, match="levels"):
        sf.dwt2_multilevel(np.ones((4, 4)), "haar", levels)  # type: ignore[arg-type]


@pytest.mark.parametrize("shape", [(4, 6), (6, 4), (2, 4)])
def test_dwt2_multilevel_needs_shapes_divisible(shape: tuple[int, int]) -> None:
    with pytest.raises(ValueError, match="divisible by 2"):
        sf.dwt2_multilevel(np.ones(shape), "haar", 2)


def test_idwt2_multilevel_rejects_bad_coefficients() -> None:
    a, one, two = [[1.0]], [[2.0]], [[2.0] * 2] * 2
    good = [one, two]
    for h, v, d, message in [
        ([one], good, good, "same nonzero count"),
        ([], [], [], "same nonzero count"),
        (good, [one, [[2.0] * 2] * 3], good, "times 2"),
        (good, good, [[[2.0, 2.0]], two], "times 2"),
        (good, good, [one, [[2.0, np.nan]] * 2], "finite"),
    ]:
        with pytest.raises(ValueError, match=message):
            sf.idwt2_multilevel(a, h, v, d, "haar")
    with pytest.raises(ValueError, match="sequence"):
        sf.idwt2_multilevel(a, "ab", good, good, "haar")
    with pytest.raises(ValueError):
        sf.idwt2_multilevel(a, good, good, good, "db1")


def test_dwt2_multilevel_refuses_an_approximation_past_the_doubles() -> None:
    big = np.finfo(float).max
    with pytest.raises(ValueError, match="past the doubles"):
        sf.dwt2_multilevel([[0.6 * big] * 4] * 4, "haar", 2)
    z = [[0.0] * 2] * 2
    with pytest.raises(ValueError, match="past the doubles"):
        sf.idwt2_multilevel([[big]], [[[big]], z], [[[big]], z], [[[big]], z], "haar")
    with _no_warning():
        w = sf.dwt2_multilevel([[0.3 * big] * 4] * 4, "haar", 2)
    assert w.approximation[0][0] == np.inf


def _swt2_arrays(w: sf.Swt2) -> list[np.ndarray]:
    return [w.approximation, *w.horizontal, *w.vertical, *w.diagonal]


@pytest.mark.parametrize("wavelet", WAVELETS)
def test_iswt2_inverts(wavelet: str) -> None:
    x = np.random.default_rng(51).standard_normal((8, 16))
    w = sf.swt2(x, wavelet, 3)
    y = sf.iswt2(w.approximation, w.horizontal, w.vertical, w.diagonal, wavelet)
    assert y == pytest.approx(x, abs=4e-14)


@pytest.mark.parametrize("wavelet", WAVELETS)
def test_swt2_keeps_the_weighted_energy(wavelet: str) -> None:
    # 4 times each approximation's energy is the next level's four arrays' energy
    x = np.random.default_rng(52).standard_normal((8, 8))
    w = sf.swt2(x, wavelet, 3)
    e = float(np.sum(w.approximation**2)) / 4**3
    for i in range(3):
        level = 3 - i
        e += (
            sum(float(np.sum(m[i] ** 2)) for m in (w.horizontal, w.vertical, w.diagonal)) / 4**level
        )
    assert e == pytest.approx(float(np.sum(x**2)), rel=1e-13, abs=0)


@pytest.mark.parametrize("wavelet", WAVELETS)
def test_swt2_level_one_is_dwt2_at_the_even_places(wavelet: str) -> None:
    x = np.random.default_rng(53).standard_normal((8, 12))
    x[0][0] = 1.5  # the top at least 1, so nothing is scaled
    w = sf.swt2(x, wavelet, 1)
    d = sf.dwt2(x, wavelet)
    assert np.array_equal(w.approximation[::2, ::2], d.approximation)
    assert np.array_equal(w.horizontal[0][::2, ::2], d.horizontal)
    assert np.array_equal(w.vertical[0][::2, ::2], d.vertical)
    assert np.array_equal(w.diagonal[0][::2, ::2], d.diagonal)


@pytest.mark.parametrize("wavelet", WAVELETS)
def test_swt2_level_one_is_swt_by_rows_then_columns(wavelet: str) -> None:
    x = np.random.default_rng(54).standard_normal((4, 6))
    x[0][0] = 2.5
    w = sf.swt2(x, wavelet, 1)
    rows = [sf.swt(r, wavelet, 1) for r in x]
    lo = np.array([r[0] for r in rows])
    hi = np.array([r[1] for r in rows])
    for m, (a, d) in (
        (lo, (w.approximation, w.horizontal[0])),
        (hi, (w.vertical[0], w.diagonal[0])),
    ):
        c = [sf.swt(col, wavelet, 1) for col in m.T]
        assert np.array_equal(np.array([v[0] for v in c]).T, a)
        assert np.array_equal(np.array([v[1] for v in c]).T, d)


@pytest.mark.parametrize("wavelet", ["haar", "db2", "db7"])
def test_swt2_is_shift_invariant(wavelet: str) -> None:
    x = np.random.default_rng(55).standard_normal((8, 8))
    w = sf.swt2(x, wavelet, 3)
    v = sf.swt2(np.roll(x, (3, 5), axis=(0, 1)), wavelet, 3)
    for p, q in zip(_swt2_arrays(w), _swt2_arrays(v), strict=True):
        assert np.array_equal(np.roll(p, (3, 5), axis=(0, 1)), q)


def test_swt2_shapes_coarsest_first() -> None:
    w = sf.swt2(np.ones((8, 16)), "db2", 3)
    assert all(m.shape == (8, 16) for m in _swt2_arrays(w))
    assert len(w.horizontal) == len(w.vertical) == len(w.diagonal) == 3


@pytest.mark.parametrize("levels", [0, -1, True, 1.0, 63, 3])
def test_swt2_rejects_bad_levels(levels: object) -> None:
    with pytest.raises(ValueError, match="levels"):
        sf.swt2(np.ones((4, 4)), "haar", levels)  # type: ignore[arg-type]


@pytest.mark.parametrize("shape", [(4, 6), (6, 4), (2, 4)])
def test_swt2_needs_shapes_divisible(shape: tuple[int, int]) -> None:
    with pytest.raises(ValueError, match="divisible by 2"):
        sf.swt2(np.ones(shape), "haar", 2)


def test_iswt2_rejects_bad_coefficients() -> None:
    a = np.ones((4, 4))
    good = [np.ones((4, 4))] * 2
    for h, v, d, message in [
        (good[:1], good, good, "same nonzero count"),
        ([], [], [], "same nonzero count"),
        (good, [a, np.ones((4, 2))], good, "approximation's shape"),
        (good, good, [a, np.ones((2, 4))], "approximation's shape"),
        (good, good, [a, np.full((4, 4), np.inf)], "finite"),
    ]:
        with pytest.raises(ValueError, match=message):
            sf.iswt2(a, h, v, d, "haar")
    with pytest.raises(ValueError, match="divisible by 2"):
        sf.iswt2(
            np.ones((2, 4)),
            [np.ones((2, 4))] * 2,
            [np.ones((2, 4))] * 2,
            [np.ones((2, 4))] * 2,
            "haar",
        )
    with pytest.raises(ValueError, match="sequence"):
        sf.iswt2(a, "ab", good, good, "haar")
    with pytest.raises(ValueError):
        sf.iswt2(a, good, good, good, "db1")


def test_swt2_refuses_an_approximation_past_the_doubles() -> None:
    big = np.finfo(float).max
    with pytest.raises(ValueError, match="past the doubles"):
        sf.swt2([[0.6 * big] * 4] * 4, "haar", 2)
    s = np.array([1.0, 1.0, -1.0, -1.0])
    z = np.zeros((4, 4))
    h = np.outer(s, np.ones(4)) * big
    v = np.outer(np.ones(4), s) * big
    d = np.outer(s, s) * big
    with pytest.raises(ValueError, match="past the doubles"):
        sf.iswt2(np.full((4, 4), big), [h, z], [v, z], [d, z], "haar")
    with _no_warning():
        w = sf.swt2([[0.3 * big] * 4] * 4, "haar", 2)
    assert w.approximation[0][0] == np.inf
