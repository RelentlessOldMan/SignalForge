"""Leave-one-out cross-validation of the Whittaker-Eilers smoother (ADR 0726)."""

from __future__ import annotations

import math
import sys
import time
from fractions import Fraction

import numpy as np
import pytest
from test_whittaker_eilers import exact_weighted

import signalforge as sf


def loo_score(x: list[float], lam: float, d: int) -> float:
    # each sample left out by a weight of 0 and predicted by the exact refit of the rest
    n = len(x)
    s = 0.0
    for i in range(n):
        w = [1.0] * n
        w[i] = 0.0
        s += (x[i] - exact_weighted(x, w, lam, d)[i]) ** 2
    return math.sqrt(s / n)


def test_hand_example() -> None:
    # x = (0, 1), d = 1, lam = 1: each sample left out is predicted by the other, so the
    # leave-one-out residuals are -1 and 1 and the score is 1
    assert sf.whittaker_eilers_cv([0.0, 1.0], 1.0, order=1) == pytest.approx(1.0, rel=1e-15, abs=0)
    # x = (0, 3, 0): leaving out the middle the refit is (0, 0, 0), error 3; leaving out the
    # first, t0 = t1 and (3 - t1)^2 + t2^2 + (t2 - t1)^2 is least at t1 = 2, t2 = 1, error -2
    got = sf.whittaker_eilers_cv([0.0, 3.0, 0.0], 1.0, order=1)
    assert got == pytest.approx(math.sqrt(17 / 3), rel=1e-15, abs=0)


@pytest.mark.parametrize("d", [1, 2, 3, 4])
@pytest.mark.parametrize("lam", [1e-3, 0.5, 1.0, 7.0, 1e4, 1e8])
def test_matches_exact_leave_one_out_refits(d: int, lam: float) -> None:
    rng = np.random.default_rng(726 + d)
    x = rng.normal(size=14).tolist()
    assert sf.whittaker_eilers_cv(x, lam, order=d) == pytest.approx(
        loo_score(x, lam, d), rel=1e-10, abs=0
    )


def poly_loo_score(x: list[float], d: int) -> float:
    # the limit of a large smoothing: each sample predicted by the least-squares polynomial of
    # degree d - 1 through the rest, solved exactly from the normal equations
    n = len(x)
    s = Fraction(0)
    for i in range(n):
        ks = [k for k in range(n) if k != i]
        m = [[Fraction(sum(k ** (p + q) for k in ks)) for q in range(d)] for p in range(d)]
        v = [sum(Fraction(k**p) * Fraction(x[k]) for k in ks) for p in range(d)]
        for c in range(d):
            for r in range(d):
                if r != c:
                    f = m[r][c] / m[c][c]
                    m[r] = [a - f * b for a, b in zip(m[r], m[c], strict=True)]
                    v[r] -= f * v[c]
        s += (Fraction(x[i]) - sum(v[p] / m[p][p] * i**p for p in range(d))) ** 2
    return math.sqrt(s / n)


@pytest.mark.parametrize("d", [1, 3, 6])
@pytest.mark.parametrize("lam", [1e20, 1e300, sys.float_info.max])
def test_unweighted_at_the_polynomial_limit(d: int, lam: float) -> None:
    # 1 - h cancelled here before ADR 0754 (3e-8 off at n = 200, order 3)
    x = np.random.default_rng(754 + d).normal(size=12).tolist()
    assert sf.whittaker_eilers_cv(x, lam, order=d) == pytest.approx(
        poly_loo_score(x, d), rel=1e-12, abs=0
    )


@pytest.mark.parametrize("d", [1, 2, 3])
def test_a_polynomial_below_the_order_scores_zero(d: int) -> None:
    # the trend is the polynomial itself and so is every refit
    x = [float((k - 3) ** (d - 1)) for k in range(12)]
    assert sf.whittaker_eilers_cv(x, 50.0, order=d) == pytest.approx(0.0, abs=1e-12)


def test_scales_exactly_with_powers_of_two() -> None:
    x = np.random.default_rng(3).normal(size=30)
    base = sf.whittaker_eilers_cv(x, 20.0, order=2)
    for k in (-1000, -300, 300, 1000):
        assert sf.whittaker_eilers_cv(np.ldexp(x, k), 20.0, order=2) == math.ldexp(base, k)


def test_a_minimum_inside_the_range() -> None:
    # a smooth curve plus noise: the score falls from lam near 0, which fits the noise, and
    # rises again towards lam = infinity, which fits a line
    k = np.arange(200)
    x = np.sin(2 * np.pi * k / 100) + np.random.default_rng(9).normal(scale=0.3, size=200)
    lams = [10.0**p for p in range(-2, 9)]
    scores = [sf.whittaker_eilers_cv(x, v, order=2) for v in lams]
    best = int(np.argmin(scores))
    assert 0 < best < len(lams) - 1


def test_all_zero_samples_score_zero() -> None:
    assert sf.whittaker_eilers_cv([0.0] * 5, 3.0) == 0.0


def test_cost_is_linear_in_the_length() -> None:
    x = np.random.default_rng(5).normal(size=50000)
    start = time.perf_counter()
    sf.whittaker_eilers_cv(x, 1e4, order=3)
    assert time.perf_counter() - start < 30


@pytest.mark.parametrize(
    ("samples", "lam", "order"),
    [
        ([1.0, 2.0, 3.0], 0.0, 2),
        ([1.0, 2.0], 1.0, 2),
        ([1.0, 2.0, 3.0], -1.0, 1),
        ([1.0, 2.0, 3.0], math.inf, 1),
        ([1.0, math.nan, 3.0], 1.0, 1),
        ([], 1.0, 1),
        ([1.0, 2.0, 3.0], 1.0, 0),
        ([1.0] * 12, 1.0, 11),
        ([1.0j, 2.0, 3.0], 1.0, 1),
    ],
)
def test_bad_arguments_raise(samples: list[complex], lam: float, order: int) -> None:
    with pytest.raises(ValueError):
        sf.whittaker_eilers_cv(samples, lam, order=order)


def test_a_score_beyond_the_doubles_raises() -> None:
    big = sys.float_info.max
    with pytest.raises(ValueError, match="exceeds"):
        sf.whittaker_eilers_cv([big, -big, big, -big, big, -big], 1e6, order=3)


def exact_weighted_score(x: list[float], w: list[float], lam: float, d: int) -> float:
    # each sample with a weight above 0 left out by a weight of 0 and predicted by the exact
    # rational refit of the rest; the weighted mean square of those errors (ADR 0746)
    n = len(x)
    row = {j: (-1) ** (d - j) * math.comb(d, j) for j in range(d + 1)}
    total = Fraction(0)
    for left in range(n):
        if w[left] == 0:
            continue
        wl = [Fraction(0) if i == left else Fraction(w[i]) for i in range(n)]
        m = [[wl[i] if i == j else Fraction(0) for j in range(n)] for i in range(n)]
        for k in range(n - d):
            for i, a in row.items():
                for j, b in row.items():
                    m[k + i][k + j] += Fraction(lam) * a * b
        rhs = [wl[i] * Fraction(x[i]) for i in range(n)]
        for col in range(n):
            for r in range(col + 1, n):
                g = m[r][col] / m[col][col]
                if g:
                    m[r] = [p - g * q for p, q in zip(m[r], m[col], strict=True)]
                    rhs[r] -= g * rhs[col]
        t = [Fraction(0)] * n
        for i in range(n - 1, left - 1, -1):
            t[i] = (rhs[i] - sum((m[i][j] * t[j] for j in range(i + 1, n)), Fraction(0))) / m[i][i]
        total += Fraction(w[left]) * (Fraction(x[left]) - t[left]) ** 2
    q = total / sum(Fraction(v) for v in w)
    if q == 0:
        return 0.0
    # the root taken at a scale near 1, so a mean square past the doubles keeps its digits
    k = (q.numerator.bit_length() - q.denominator.bit_length()) // 2
    return math.ldexp(math.sqrt(q / Fraction(4) ** k), k)


def test_weighted_hand_example() -> None:
    # x = (0, 3, 0), w = (1, 2, 1), d = 1, lam = 1. Leaving out the middle the refit is 0, error 3.
    # Leaving out the first, t0 = t1 and 2(3 - t1)^2 + t2^2 + (t2 - t1)^2 is least at t2 = t1/2,
    # t1 = 12/5, error -12/5; the last is the mirror image. sqrt((2 144/25 + 2 9)/4) = sqrt(738)/10
    got = sf.whittaker_eilers_cv([0.0, 3.0, 0.0], 1.0, order=1, weights=[1.0, 2.0, 1.0])
    assert got == pytest.approx(math.sqrt(738) / 10, rel=1e-15, abs=0)


@pytest.mark.parametrize("d", [1, 2, 3, 4, 6])
@pytest.mark.parametrize("lam", [1e-3, 1.0, 50.0, 1e6])
def test_weights_of_one_give_the_unweighted_score(d: int, lam: float) -> None:
    x = np.random.default_rng(746 + d).normal(size=20)
    want = sf.whittaker_eilers_cv(x, lam, order=d)
    got = sf.whittaker_eilers_cv(x, lam, order=d, weights=np.ones(20))
    assert got == pytest.approx(want, rel=1e-11, abs=0)


@pytest.mark.parametrize("d", [1, 2, 3, 4])
@pytest.mark.parametrize("lam", [1e-12, 1e-6, 1.0, 1e4, 1e10])
def test_weighted_matches_exact_leave_one_out_refits(d: int, lam: float) -> None:
    rng = np.random.default_rng(7460 + d)
    x = rng.normal(size=14).tolist()
    w = rng.uniform(0.2, 3.0, size=14).tolist()
    w[3] = w[4] = w[9] = 0.0  # gaps
    want = exact_weighted_score(x, w, lam, d)
    got = sf.whittaker_eilers_cv(x, lam, order=d, weights=w)
    assert got == pytest.approx(want, rel=1e-12, abs=0)


@pytest.mark.parametrize("lam", [1e-12, 1e10])
def test_weighted_keeps_its_digits_at_order_six(lam: float) -> None:
    # at lam = 1e-12 each h is near 1 and t near x, so (x - t)/(1 - h) cancels; at 1e10 the
    # trend is near a polynomial, so its differences cancel, and the recurrence for (R^T R)^-1
    # loses digits away from R's last row (ADR 0746)
    x = [math.sin(k / 3) + 0.3 * math.cos(1.7 * k) for k in range(16)]
    w = [1.0] * 16
    want = exact_weighted_score(x, w, lam, 6)
    assert sf.whittaker_eilers_cv(x, lam, order=6, weights=w) == pytest.approx(
        want, rel=1e-11, abs=0
    )


@pytest.mark.parametrize("d", [7, 8, 9, 10])
@pytest.mark.parametrize("lam", [1e-3, 1.0, 1e6, 1e12])
def test_orders_up_to_ten(d: int, lam: float) -> None:
    # as the trend allows (ADR 0755); each refit solved directly keeps the digits
    rng = np.random.default_rng(755 + d)
    x = rng.normal(size=20).tolist()
    w = rng.uniform(0.2, 3.0, size=20).tolist()
    assert sf.whittaker_eilers_cv(x, lam, order=d) == pytest.approx(
        loo_score(x, lam, d), rel=1e-10, abs=0
    )
    assert sf.whittaker_eilers_cv(x, lam, order=d, weights=w) == pytest.approx(
        exact_weighted_score(x, w, lam, d), rel=1e-10, abs=0
    )


@pytest.mark.parametrize(("lo", "hi"), [(4, 11), (0, 11), (4, 20), (9, 16)])
def test_gaps_at_the_ends_keep_the_digits(lo: int, hi: int) -> None:
    # gaps before the first weight above 0 and after the last change no scored error, so they
    # are trimmed: left in, R's rows over them lost digits, 0.0213 for the exact 0.00272 at
    # samples 4 to 10 of 20 (review of ADR 0746, ADR 0750)
    x = [math.sin(k / 3) + 0.3 * math.cos(1.7 * k) for k in range(20)]
    w = [1.0 if lo <= k < hi else 0.0 for k in range(20)]
    want = exact_weighted_score(x, w, 1e10, 6)
    assert sf.whittaker_eilers_cv(x, 1e10, order=6, weights=w) == pytest.approx(
        want, rel=1e-10, abs=0
    )


@pytest.mark.parametrize("w", [1e-310, 5e-324, 1e-200])
@pytest.mark.parametrize("lam", [1.0, 1e300])
def test_weights_far_below_the_smoothing(w: float, lam: float) -> None:
    # below w/lam = 2^-600 the trend is the weighted polynomial fit to far below rounding, so the
    # smoothing is lowered to 2^600 w; left alone, R's rows 2^515 apart overflowed the recurrence
    # and raised "singular in doubles" (review of ADR 0746, ADR 0751)
    x = [1.0, 2.0, 0.5, 3.0, 1.5]
    want = exact_weighted_score(x, [w] * 5, lam, 2)
    got = sf.whittaker_eilers_cv(x, lam, order=2, weights=[w] * 5)
    assert got == pytest.approx(want, rel=1e-14, abs=0)


def test_the_weights_are_checked_last() -> None:
    # as in C#: order, smoothing, samples, then weights, so both name the same bad argument first
    x = [1.0, 2.0, 0.5, 3.0]
    with pytest.raises(ValueError, match="order"):
        sf.whittaker_eilers_cv(x, 1.0, order=11, weights=[1.0, 1.0])
    with pytest.raises(ValueError, match="smoothing"):
        sf.whittaker_eilers_cv(x, -1.0, weights=[1.0, 1.0])
    with pytest.raises(ValueError, match="samples must be finite"):
        sf.whittaker_eilers_cv([1.0, math.nan, 0.5, 3.0], 1.0, weights=[1.0, 1.0])
    with pytest.raises(ValueError, match="longer than order"):
        sf.whittaker_eilers_cv(x, 1.0, order=4, weights=[-1.0])


SPREAD_X = [0.3, -1.2, 0.8, 2.1, -0.4, 1.7, -2.2, 0.9, 0.1, -1.5, 1.1, -0.6, 0.5]


@pytest.mark.parametrize(
    ("heavy", "order", "lam"),
    [(2, 6, 1e10), (4, 6, 1e6), (4, 4, 1e10), (4, 6, 1e10), (3, 5, 1.0)],
)
def test_weights_over_sixteen_decades(heavy: int, order: int, lam: float) -> None:
    # every heavy-th weight 1e8, the rest 1e-8: the heavy samples' 1 - h cancelled and so did
    # the other form, up to 5 times off (review of ADR 0746); each refit is now solved
    # directly (ADR 0753)
    w = [1e8 if i % heavy == 1 else 1e-8 for i in range(13)]
    want = exact_weighted_score(SPREAD_X, w, lam, order)
    got = sf.whittaker_eilers_cv(SPREAD_X, lam, order=order, weights=w)
    assert got == pytest.approx(want, rel=1e-12, abs=0)


@pytest.mark.parametrize("seed", range(6))
def test_random_weights_over_many_decades(seed: int) -> None:
    rng = np.random.default_rng(seed)
    order = 1 + seed % 6
    x = rng.normal(size=16).tolist()
    w = (10.0 ** rng.uniform(-8, 8, 16)).tolist()
    for lam in (1e-6, 1.0, 1e10):
        want = exact_weighted_score(x, w, lam, order)
        got = sf.whittaker_eilers_cv(x, lam, order=order, weights=w)
        assert got == pytest.approx(want, rel=1e-11, abs=0)


@pytest.mark.parametrize("seed", range(4))
def test_a_mean_of_subnormal_terms_keeps_its_digits(seed: int) -> None:
    # one far sample weighted 1e-315, the rest near 1e-160 weighted 1: each term w e^2, over the
    # largest weight and error, is subnormal, and summed so it was 1.9e-9 off (review of ADR
    # 0746, ADR 0752)
    x = (np.random.default_rng(seed).normal(size=10) * 1e-160).tolist()
    x[6] = 1.0
    w = [1.0] * 10
    w[6] = 1e-315
    want = exact_weighted_score(x, w, 1.0, 2)
    assert sf.whittaker_eilers_cv(x, 1.0, order=2, weights=w) == pytest.approx(
        want, rel=1e-14, abs=0
    )


def test_weights_near_the_largest_double() -> None:
    # their sum is past the doubles unless each is divided by the largest first (ADR 0752)
    x = np.random.default_rng(11).normal(size=8).tolist()
    w = [1.7e308, 1.1e308, 1.7e308, 0.9e308, 1.7e308, 1.7e308, 1.3e308, 1.7e308]
    want = exact_weighted_score(x, w, 1.0, 2)
    assert sf.whittaker_eilers_cv(x, 1.0, order=2, weights=w) == pytest.approx(
        want, rel=1e-13, abs=0
    )


@pytest.mark.parametrize("seed", range(40))
def test_a_gap_is_not_scored_and_its_sample_is_unused(seed: int) -> None:
    # to the bit: the samples' power of 2 comes from those weighted above 0 (ADR 0752); taken
    # from all, 1e6 at the gap changed the rounding in 25 of 200 seeds
    x = np.random.default_rng(seed).normal(size=12)
    w = np.ones(12)
    w[5] = 0.0
    base = sf.whittaker_eilers_cv(x, 3.0, order=2, weights=w)
    x[5] = 1e6
    assert sf.whittaker_eilers_cv(x, 3.0, order=2, weights=w) == base


def test_a_huge_gap_sample_beside_tiny_samples() -> None:
    # 1e300 at a gap set the scale, the samples near 1e-300 went to 0 and so did the score
    # (ADR 0752)
    x = (np.random.default_rng(5).normal(size=10) * 1e-300).tolist()
    w = [1.0] * 10
    x[4] = 1e300
    w[4] = 0.0
    want = exact_weighted_score(x, w, 3.0, 2)
    got = sf.whittaker_eilers_cv(x, 3.0, order=2, weights=w)
    assert got == pytest.approx(want, rel=1e-13, abs=0)


def test_weighted_scalings() -> None:
    x = np.random.default_rng(9).normal(size=18)
    w = np.random.default_rng(10).uniform(0.5, 2.0, size=18)
    base = sf.whittaker_eilers_cv(x, 20.0, order=2, weights=w)
    # the weights and the smoothing times one factor leave the trend and the score alone
    assert sf.whittaker_eilers_cv(x, 80.0, order=2, weights=4 * w) == pytest.approx(
        base, rel=1e-14, abs=0
    )
    for k in (-1000, 1000):
        got = sf.whittaker_eilers_cv(np.ldexp(x, k), 20.0, order=2, weights=w)
        assert got == math.ldexp(base, k)


def test_exactly_one_more_weight_than_the_order() -> None:
    # each refit has order weights above 0 left: x = (1, 9, 4), w = (3, 0, 1), d = 1, so each of
    # the two scored samples is predicted by the other: errors -3 and 3, score 3
    got = sf.whittaker_eilers_cv([1.0, 9.0, 4.0], 2.0, order=1, weights=[3.0, 0.0, 1.0])
    assert got == pytest.approx(3.0, rel=1e-15, abs=0)


@pytest.mark.parametrize(
    "w",
    [
        [1.0, 1.0, 1.0],
        [1.0, -1.0, 1.0, 1.0],
        [1.0, math.nan, 1.0, 1.0],
        [1.0, math.inf, 1.0, 1.0],
        [1.0, 1j, 1.0, 1.0],
        [1.0, 0.0, 0.0, 1.0],  # only order weights above 0
        [0.0, 0.0, 0.0, 0.0],
    ],
)
def test_weighted_rejects_bad_weights(w: list[complex]) -> None:
    with pytest.raises(ValueError, match="weights"):
        sf.whittaker_eilers_cv([1.0, 2.0, 0.5, 3.0], 1.0, order=2, weights=w)


def test_only_order_weights_above_zero_are_refused_by_their_rule() -> None:
    # without the rule each leave-one-out refit would be short of a weight, and h = 1 would be
    # refused later as a singular system
    with pytest.raises(ValueError, match="more than order"):
        sf.whittaker_eilers_cv([1.0, 2.0, 0.5, 3.0], 1.0, order=2, weights=[1.0, 0.0, 0.0, 1.0])
