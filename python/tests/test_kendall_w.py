"""Kendall's W (ADR 0379)."""

from __future__ import annotations

import itertools

import numpy as np
import pytest

import signalforge as sf


def test_matches_the_mean_spearman_correlation_without_ties() -> None:
    rng = np.random.default_rng(103)
    common = rng.standard_normal(30)
    rows = common + rng.standard_normal((6, 30))
    rs = [sf.spearman_correlation(rows[i], rows[j]) for i, j in itertools.combinations(range(6), 2)]
    expected = (5 * np.mean(rs) + 1) / 6
    assert sf.kendall_w(rows) == pytest.approx(expected, abs=1e-12)


def test_does_not_depend_on_the_order_of_the_items() -> None:
    rng = np.random.default_rng(104)
    rows = rng.integers(0, 5, (4, 20)).astype(float)
    order = rng.permutation(20)
    assert sf.kendall_w(rows[:, order]) == pytest.approx(sf.kendall_w(rows), abs=1e-14)


def test_rejects_one_dimensional_ratings() -> None:
    with pytest.raises(ValueError):
        sf.kendall_w([1.0, 2.0, 3.0])


def test_rejects_ragged_rows() -> None:
    with pytest.raises(ValueError):
        sf.kendall_w([[1.0, 2.0, 3.0], [1.0, 2.0]])


def test_identical_raters_of_over_a_million_items_agree_fully() -> None:
    # m^2 (n^3 - n) is past 2^63 here, and 12S/3 past 2^64; raters with the same order give W = 1
    r = np.arange(1_600_000, dtype=float)
    assert sf.kendall_w(np.vstack((r, r, r, r))) == 1.0  # both sides exact and equal (ADR 0642)


def test_a_rater_tying_over_two_million_items_counts_its_ties_exactly() -> None:
    # t^3 - t is past 2^63 for t = 2 100 000; with one rater tying every item and the other
    # tying none, R_j - m(n + 1)/2 = j - (n + 1)/2, so S = (n^3 - n)/12 and the denominator is
    # 4(n^3 - n) - 2(n^3 - n): W = 1/2, exactly, as both sides are exact (ADR 0642)
    n = 2_100_000
    assert sf.kendall_w(np.vstack((np.zeros(n), np.arange(n, dtype=float)))) == 0.5


def test_is_the_exact_ratio_rounded_on_each_side() -> None:
    # 12S and the denominator from exact fractions of the mean ranks, each rounded to a double
    # once, then divided (ADR 0642); the ranks are summed by hand here, not by SignalForge
    from fractions import Fraction

    rng = np.random.default_rng(105)
    for _ in range(50):
        m, n = int(rng.integers(2, 7)), int(rng.integers(2, 40))
        rows = rng.integers(0, 6, (m, n)).astype(float)
        sums = [Fraction(0)] * n
        ties = 0
        for row in rows.tolist():
            for j, v in enumerate(row):
                below = sum(1 for u in row if u < v)
                same = sum(1 for u in row if u == v)
                sums[j] += below + Fraction(same + 1, 2)
            for v in set(row):
                t = row.count(v)
                ties += t**3 - t
        s12 = 12 * sum((r - Fraction(m * (n + 1), 2)) ** 2 for r in sums)
        den = m * m * (n**3 - n) - m * ties
        if den == 0:
            continue
        assert s12.denominator == 1
        assert sf.kendall_w(rows) == float(s12.numerator) / float(den)


def test_rounds_each_side_once_then_divides() -> None:
    # the second rater ranks item j at 3j mod n + 1; without ties, 12S and the denominator
    # 4(n^3 - n) are past 2^53, and rounding each once before dividing gives a double above the
    # exact ratio's (ADR 0642)
    n = 1_000_003
    j = np.arange(n, dtype=np.int64)
    k = (3 * j) % n
    s12 = 12 * sum(v * v for v in (j + k + 2 - (n + 1)).tolist())
    den = 4 * (n**3 - n)
    expected = float(s12) / float(den)
    assert expected == 0.6666663333346667
    assert s12 / den != expected
    assert sf.kendall_w(np.vstack((j, k)).astype(float)) == expected
