"""expm1 of arguments from 703 to 709.78, where exp(x) - 1 is finite but (exp(x) - 1) x is not,
through the public callers (the C# library's expm1 overflowed there)."""

import math

import pytest

import signalforge as sf


def test_ca_cfar_with_one_training_cell_and_pfa_near_the_top() -> None:
    # one cell at the ends: 1/pfa - 1 = 1e306; two in the middle: 2 (1e153 - 1)
    r = sf.ca_cfar([1.0, 1.0, 1.0], 0, 1, 1e-306)
    assert list(r.thresholds) == pytest.approx([1e306, 2e153, 1e306], rel=1e-12, abs=0)


def test_mu_law_expand_with_mu_near_the_top() -> None:
    # ((1 + mu)^|y| - 1)/mu: 1 at y = 1, and (sqrt(1 + mu) - 1)/mu = 1e-153 at y = 1/2
    x = sf.mu_law_expand([1.0, 0.5, -1.0], 1e306)
    assert list(x) == pytest.approx([1.0, 1e-153, -1.0], rel=1e-12, abs=0)


def test_sharma_mittal_with_a_degree_near_the_top() -> None:
    # two equal shares: R = ln 2, so expm1((1 - r) ln 2)/(1 - r) = (2^1016 - 1)/1016 at r = -1015
    want = math.ldexp(1.0, 1016) / 1016
    assert sf.sharma_mittal_diversity([1.0, 1.0], 2.0, -1015.0) == pytest.approx(
        want, rel=1e-12, abs=0
    )


def test_sharma_mittal_past_the_range_of_exp() -> None:
    # (2^(1 - r) - 1)/(1 - r) at r = -1030: 2^1031/1031, finite though exp((1 - r) ln 2) is not
    want = math.ldexp(1.0 / 1031, 1031)
    assert sf.sharma_mittal_diversity([1.0, 1.0], 2.0, -1030.0) == pytest.approx(
        want, rel=1e-12, abs=0
    )


def test_sharma_mittal_past_the_doubles() -> None:
    # 2^1101/1101 is past the doubles
    assert sf.sharma_mittal_diversity([1.0, 1.0], 2.0, -1100.0) == math.inf
