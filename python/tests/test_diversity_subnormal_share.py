"""Tsallis and Patil-Taillie diversity with a share near 2^-1074 (ADR 0701)."""

import math

import pytest

import signalforge as sf

TINY = math.ldexp(1.0, -1074)


@pytest.mark.parametrize(
    ("order", "want"),
    [
        # -(sum p expm1((q - 1) ln p))/(q - 1) = sum (p^q - p)/(1 - q); the share 1 adds 0
        (0.0, 1.0),
        (0.03, 2.0 ** (-1074 * 0.03) / 0.97),
        (0.05, 2.0 ** (-1074 * 0.05) / 0.95),
    ],
)
def test_tsallis_diversity_with_a_subnormal_share(order: float, want: float) -> None:
    assert sf.tsallis_diversity([TINY, 1.0], order) == pytest.approx(want, rel=1e-12, abs=0)


def test_tsallis_diversity_counts_every_subnormal_share() -> None:
    # q = 0: K - 1, each tiny share giving 1 - p = 1
    assert sf.tsallis_diversity([TINY, 1.0, TINY, TINY], 0.0) == pytest.approx(
        3.0, rel=1e-15, abs=0
    )


@pytest.mark.parametrize(
    ("beta", "want"),
    [
        (-1.0, 1.0),
        (-0.97, 2.0 ** (-1074 * 0.03) / 0.97),
        (-0.95, 2.0 ** (-1074 * 0.05) / 0.95),
    ],
)
def test_patil_taillie_diversity_with_a_subnormal_share(beta: float, want: float) -> None:
    assert sf.patil_taillie_diversity([TINY, 1.0], beta) == pytest.approx(want, rel=1e-12, abs=0)


def test_tsallis_evenness_with_a_subnormal_share() -> None:
    # q = 0: the diversity K - 1 = 1 over its maximum K - 1 = 1
    assert sf.tsallis_evenness([TINY, 1.0], 0.0) == pytest.approx(1.0, rel=1e-15, abs=0)
