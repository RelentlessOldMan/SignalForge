"""The normalized equalizer step at the ends of the doubles (conventions: Synchronization, LMS
equalizer; ADR 0942)."""

from __future__ import annotations

import math

import numpy as np
import pytest

import signalforge as sf

CHANNEL = [1, 0.35 - 0.2j, -0.1 + 0.05j]
A = sf.qpsk_map(sf.prbs(15, 120))
X = np.convolve(A, CHANNEL)[: A.size] * (0.6 - 0.8j)


@pytest.mark.parametrize("k", [-530, 530])
def test_lms_and_dfe_scale_exactly(k: int) -> None:
    # samples and references times 2^k leave the taps as they were and scale the output by 2^k:
    # mu/P and P itself stay in the doubles though |u|^2 does not
    s = 2.0**k
    r = sf.lms_equalizer(X, A, 5, 0.1)
    q = sf.lms_equalizer(X * s, A * s, 5, 0.1)
    np.testing.assert_array_equal(q.taps, r.taps)
    np.testing.assert_array_equal(q.symbols, r.symbols * s)
    d = sf.dfe_equalizer(X, A, 5, 2, 0.1)
    f = sf.dfe_equalizer(X * s, A * s, 5, 2, 0.1)
    np.testing.assert_array_equal(f.taps, d.taps)
    np.testing.assert_array_equal(f.feedback_taps, d.feedback_taps)
    np.testing.assert_array_equal(f.errors, d.errors * s)


@pytest.mark.parametrize("k", [-540, 540])
def test_lms_one_tap_at_mu_one(k: int) -> None:
    # by hand: with one tap and mu = 1 an update makes w x = d, so from w = 0 the tap is 1/g
    # (from w = 1 at k = 540 the update's 1 - 1 cancels 2^-540, as the recurrence does)
    g = 2.0**k * (0.6 - 0.8j)
    r = sf.lms_equalizer(A[:6] * g, A[:6], 1, 1.0, initial_taps=[0])
    np.testing.assert_allclose(r.taps, [1 / g], rtol=1e-15)
    np.testing.assert_allclose(r.symbols[1:], A[1:6], rtol=1e-15)


def test_blind_one_tap_tiny_gain() -> None:
    # by hand: one tap on x = g a goes w -> w (1 + mu (R - |w g|^2)) for CMA on |a| = 1, and
    # w -> w (1 + mu (R - (w g)^2/2)) for MMA on real g and QPSK; |w g|^2 is under 2^-1000 here
    g = 2.0**-540
    n = 40
    c = sf.cma_equalizer(A[:n] * g, 1, 0.1)
    assert c.taps[0] == pytest.approx(1.1**n, rel=1e-12, abs=0)
    m = sf.mma_equalizer(A[:n] * g, 1, 0.1)
    assert m.taps[0] == pytest.approx(1.05**n, rel=1e-12, abs=0)
    assert math.isfinite(abs(c.symbols[-1])) and math.isfinite(abs(m.symbols[-1]))


def test_step_past_the_doubles_keeps_its_sign() -> None:
    # by hand: x = 2^-1074, d = -1, from w = 0 at step 1: w = d/x = -2^1074, past the doubles, so
    # its real part is -inf (the imaginary part is inf times 0)
    r = sf.lms_equalizer([5e-324], [-1], 1, 1.0, initial_taps=[0])
    assert r.taps[0].real == -math.inf


def test_dfe_scales_forward_and_feedback_together() -> None:
    # by hand: one tap each from 0 at step 1; x_0 = 0 gives no update and p_1 = d_0 = j; at n = 1,
    # u = -2^-540 and P = 1 + 2^-1080 = 1, so e = d_1 = -1 gives w = -conj(u) = 2^-540 and
    # b = -conj(j) = j; a scale taken over u alone would put |p_1|^2 past the doubles
    r = sf.dfe_equalizer(
        [0, -(2.0**-540)], [1j, -1], 1, 1, 1.0, initial_taps=[0], initial_feedback=[0]
    )
    assert r.taps[0] == 2.0**-540
    assert r.feedback_taps[0] == 1j


def test_error_past_half_the_doubles() -> None:
    # by hand: one tap from 1 at step 2, x = 2^996, d = 1.7e308: e = d - 2^996 and the update is
    # 2 e / 2^996, so w = 2 d / 2^996 - 1, though (mu/P') e alone is past the doubles; the DFE's
    # feedback tap meets no past decision and stays 0 (ADR 0948)
    from fractions import Fraction

    want = float(2 * Fraction(1.7e308) / 2**996 - 1)
    r = sf.lms_equalizer([2.0**996], [1.7e308], 1, 2.0)
    assert r.taps[0] == pytest.approx(want, rel=1e-15, abs=0)
    d = sf.dfe_equalizer([2.0**996], [1.7e308], 1, 1, 2.0)
    assert d.taps[0] == pytest.approx(want, rel=1e-15, abs=0)
    assert d.feedback_taps[0] == 0
    # the imaginary part alone: d = 1.7e308 j gives e = -2^996 + 1.7e308 j and, exactly,
    # w = 1 + 2 e / 2^996 = -1 + (1.7e308 / 2^995) j
    want_j = complex(-1, math.ldexp(1.7e308, -995))
    assert sf.lms_equalizer([2.0**996], [1.7e308j], 1, 2.0).taps[0] == want_j
    assert sf.dfe_equalizer([2.0**996], [1.7e308j], 1, 1, 2.0).taps[0] == want_j


@pytest.mark.parametrize(("x", "d", "mu"), [(5e-320, 1.7e-319, 0.3), (1e-315, 3.3e-315, 0.7)])
def test_error_under_the_normal_doubles(x: float, d: float, mu: float) -> None:
    # by hand: one tap from 1, x and d subnormal: e = d - x and w = 1 + mu (d - x)/x; (mu/P') e
    # alone is subnormal and lost bits before the 2^-k scale put it back (ADR 0952)
    from fractions import Fraction

    want = float(1 + Fraction(mu) * (Fraction(d) - Fraction(x)) / Fraction(x))
    assert sf.lms_equalizer([x], [d], 1, mu).taps[0] == pytest.approx(want, rel=1e-15, abs=0)
    assert sf.dfe_equalizer([x], [d], 1, 1, mu).taps[0] == pytest.approx(want, rel=1e-15, abs=0)
    want_j = complex(1, float(Fraction(mu) * Fraction(d) / Fraction(x)))
    got_j = sf.lms_equalizer([x], [complex(x, d)], 1, mu).taps[0]
    assert got_j == pytest.approx(want_j, rel=1e-15, abs=0)
