"""Rapp's amplifier with AM/PM (conventions: Channel, Amplifier models, Modified Rapp;
ADR 0795)."""

from __future__ import annotations

import cmath
import math
from typing import Any

import numpy as np
import pytest

import signalforge as sf

# a set of the kind published for 60 GHz amplifiers, its -345 degrees in radians
RAPP = (4.65, 0.58, 0.81)
PHASE = (math.radians(-345.0), 0.17, 4.0)


def phase(r: Any, a: float, b: float, q: float) -> Any:  # a float or an array of them
    return a * r**q / (1 + (r / b) ** q)


def test_the_amplitude_is_rapps_and_the_phase_the_formula() -> None:
    x = np.array(
        [cmath.rect(r, t) for r, t in zip(np.geomspace(1e-3, 30.0, 50), range(50), strict=True)]
    )
    y = sf.modified_rapp_amplifier(x, *RAPP, *PHASE)
    rapp = sf.rapp_amplifier(x, *RAPP)
    np.testing.assert_allclose(np.abs(y), np.abs(rapp), rtol=1e-15, atol=0)
    want = np.array([phase(abs(v), *PHASE) for v in x])
    np.testing.assert_allclose(np.angle(y / rapp), want, rtol=1e-13, atol=1e-15)


def test_by_hand() -> None:
    a = PHASE[0]
    # at r = b the phase is half its limit a b^q; far below, a r^q; far above, the limit
    y = sf.modified_rapp_amplifier([0.17, 1e-4, 1e300], *RAPP, *PHASE)
    limit = a * 0.17**4
    assert cmath.phase(y[0]) == pytest.approx(limit / 2, rel=1e-14, abs=0)
    assert cmath.phase(y[1]) == pytest.approx(a * 1e-16, rel=1e-12, abs=0)  # (r/b)^q = 1.2e-13
    assert cmath.phase(y[2]) == pytest.approx(limit, rel=1e-14, abs=0)
    assert abs(y[2]) == pytest.approx(RAPP[1], rel=1e-15, abs=0)
    # -345 degrees times 0.17^4/2 = 0.000835210/2: -0.144074 degrees
    assert math.degrees(cmath.phase(y[0])) == pytest.approx(-0.14407373, rel=1e-7, abs=0)


def test_no_phase_is_rapp_exactly() -> None:
    x = np.array([0.1, 0.3j, 2 - 1j, 1e300])
    y = sf.modified_rapp_amplifier(x, *RAPP, 0.0, 0.17, 4.0)
    assert np.array_equal(y, sf.rapp_amplifier(x, *RAPP))


def test_no_phase_is_rapp_even_where_the_powers_overflow() -> None:
    # b^q and r^q are past the doubles, even their quarter powers with q = 40, but a = 0 makes
    # no phase at all
    for x, b, q in (([1e250], 1e200, 2.0), ([1e200], 1e300, 2.0), ([1e250], 1e300, 40.0)):
        y = sf.modified_rapp_amplifier(x, *RAPP, 0.0, b, q)
        assert np.array_equal(y, sf.rapp_amplifier(x, *RAPP))


@pytest.mark.parametrize("sign", [1.0, -1.0])
def test_a_finite_phase_through_powers_past_the_doubles(sign: float) -> None:
    # r^q (below b) or b^q (above it) overflows and a, subnormal, brings a r^q or a b^q to 1, so
    # the phase is 1/(1 + (r/b)^±q) = 1 exactly; with q = 4, (b/r)^q or (r/b)^q overflows too
    cases = (
        (530, 700, 2, -1060),
        (700, 530, 2, -1060),
        (265, 1000, 4, -1060),
        (1000, 266, 4, -1064),
    )
    for r_exp, b_exp, q, a_exp in cases:
        r, b, a = 2.0**r_exp, 2.0**b_exp, 2.0**a_exp
        y = sf.modified_rapp_amplifier([r], *RAPP, sign * a, b, q)
        want = sf.rapp_amplifier([r], *RAPP) * cmath.exp(sign * 1j)
        np.testing.assert_allclose(y, want, rtol=1e-15, atol=0)


@pytest.mark.parametrize("q", [0.5, 1.0, 2.0, 4.0, 7.5])
def test_the_branches_meet_at_the_phase_saturation(q: float) -> None:
    b = 0.3
    rs = [b * (1 - 1e-12), b, b * (1 + 1e-12)]
    y = sf.modified_rapp_amplifier(rs, *RAPP, 1.5, b, q)
    got = [cmath.phase(v) for v in y]
    assert got == pytest.approx([phase(r, 1.5, b, q) for r in rs], rel=1e-14, abs=0)
    assert abs(got[2] - got[0]) < 1e-11


def test_am_am_pm_reads_the_curves_back() -> None:
    edges = np.arange(-40.0, 10.25, 0.5)
    rad = 10 ** ((edges[:-1] + edges[1:]) / 2 / 20)
    x = (rad[:, None] * np.exp(1j * np.array([0.2, 1.9, -2.4]))[None, :]).ravel()
    m = sf.am_am_pm(x, sf.modified_rapp_amplifier(x, *RAPP, *PHASE), edges)
    r = 10 ** (m.levels_db / 20)
    g, a_sat, p = RAPP
    amp = g * r / (1 + (g * r / a_sat) ** (2 * p)) ** (1 / (2 * p))
    np.testing.assert_allclose(m.gain_db, 20 * np.log10(amp / r), atol=1e-10)
    np.testing.assert_allclose(m.phase_deg, np.degrees(phase(r, *PHASE)), atol=1e-10)


def test_real_input_zero_and_nan() -> None:
    with np.errstate(invalid="ignore"):  # Rapp's x/r of a NaN sample
        y = sf.modified_rapp_amplifier([0.0, 0.2, math.nan], *RAPP, *PHASE)
    assert y.dtype == np.complex128
    assert y[0] == 0
    assert cmath.phase(y[1]) == pytest.approx(phase(0.2, *PHASE), rel=1e-14, abs=0)
    assert math.isnan(y[2].real) and math.isnan(y[2].imag)
    assert sf.modified_rapp_amplifier([], *RAPP, *PHASE).shape == (0,)


def test_a_phase_past_the_doubles_is_not_finite() -> None:
    # b^q = 1e400 overflows, as the formula's limit does
    y = sf.modified_rapp_amplifier([1e250], *RAPP, 1.0, 1e200, 2.0)
    assert not np.isfinite(y[0])


@pytest.mark.parametrize(
    ("phase_params", "match"),
    [
        ((math.inf, 0.17, 4.0), "phase_scale"),
        ((math.nan, 0.17, 4.0), "phase_scale"),
        ((1.0, 0.0, 4.0), "phase_saturation"),
        ((1.0, -0.17, 4.0), "phase_saturation"),
        ((1.0, math.inf, 4.0), "phase_saturation"),
        ((1.0, 0.17, 0.0), "phase_power"),
        ((1.0, 0.17, -4.0), "phase_power"),
        ((1.0, 0.17, math.nan), "phase_power"),
        ((1.0, -0.17, math.nan), "^phase_saturation"),  # checked in order, as in C#
    ],
)
def test_bad_phase_arguments(phase_params: tuple[float, float, float], match: str) -> None:
    with pytest.raises(ValueError, match=match):
        sf.modified_rapp_amplifier([0.1], *RAPP, *phase_params)


@pytest.mark.parametrize(
    ("rapp", "match"),
    [
        ((0.0, 0.58, 0.81), "gain"),
        ((4.65, math.inf, 0.81), "saturation"),
        ((4.65, 0.58, 0.0), "smoothness"),
    ],
)
def test_bad_rapp_arguments(rapp: tuple[float, float, float], match: str) -> None:
    with pytest.raises(ValueError, match=match):
        sf.modified_rapp_amplifier([0.1], *rapp, *PHASE)
