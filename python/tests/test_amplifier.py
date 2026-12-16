"""Saleh, Rapp and Ghorbani amplifier models (conventions: Channel, Amplifier models; ADRs 0114
and 0646)."""

import math

import numpy as np
import pytest
from numpy.typing import NDArray

from signalforge import (
    am_am_pm,
    gain_compression,
    ghorbani_amplifier,
    memory_polynomial,
    rapp_amplifier,
    saleh_amplifier,
)

TWT = (2.1587, 1.1517, 4.0033, 9.1040)


def _sweep(
    lo_db: float, hi_db: float, step: float
) -> tuple[NDArray[np.float64], NDArray[np.complex128]]:
    edges = np.arange(lo_db, hi_db + step / 2, step)
    rad = 10 ** ((edges[:-1] + edges[1:]) / 2 / 20)
    th = np.array([0.2, 1.9, -2.4])
    x = (rad[:, None] * np.exp(1j * th)[None, :]).ravel()
    return np.asarray(edges, dtype=np.float64), np.asarray(x, dtype=np.complex128)


def test_am_am_pm_reads_the_saleh_curves_back() -> None:
    aa, ba, ap, bp = TWT
    edges, x = _sweep(-30.0, 10.0, 0.5)
    r = am_am_pm(x, saleh_amplifier(x, *TWT), edges)
    rad = 10 ** (r.levels_db / 20)
    np.testing.assert_allclose(r.gain_db, 20 * np.log10(aa / (1 + ba * rad**2)), atol=1e-10)
    phi = ap * rad**2 / (1 + bp * rad**2)
    np.testing.assert_allclose(r.phase_deg, np.degrees(phi), atol=1e-10)


def test_saleh_output_peaks_at_one_over_root_beta() -> None:
    aa, ba = TWT[0], TWT[1]
    r = np.linspace(0.01, 3, 30001)
    out = np.abs(saleh_amplifier(r, *TWT))
    k = int(np.argmax(out))
    assert r[k] == pytest.approx(1 / math.sqrt(ba), abs=1e-4)
    assert out[k] == pytest.approx(aa / (2 * math.sqrt(ba)), rel=1e-9, abs=0)


@pytest.mark.parametrize("p", [0.5, 1.0, 2.0, 5.0])
def test_gain_compression_finds_rapps_one_db_point(p: float) -> None:
    g, a_sat = 3.0, 0.5
    edges, x = _sweep(-160.0, 20.0, 0.02)
    r = am_am_pm(x, rapp_amplifier(x, g, a_sat, p), edges)
    np.testing.assert_allclose(r.phase_deg, 0.0, atol=1e-12)
    c = gain_compression(r.levels_db, r.levels_db + r.gain_db)
    expected = 20 * math.log10(a_sat / g * (10 ** (p / 10) - 1) ** (1 / (2 * p)))
    assert c.input_point_db == pytest.approx(expected, abs=1e-3)
    assert c.small_signal_gain_db == pytest.approx(20 * math.log10(g), abs=1e-5)


def test_rapp_is_continuous_at_the_knee_and_saturates() -> None:
    g, a_sat, p = 2.0, 1.0, 1.5
    knee = a_sat / g
    y = rapp_amplifier([knee * (1 - 1e-12), knee, knee * (1 + 1e-12)], g, a_sat, p)
    np.testing.assert_allclose(np.abs(y), a_sat / 2 ** (1 / (2 * p)), rtol=1e-11)
    big = rapp_amplifier([1e200j, -1e300 + 0j], g, a_sat, p)
    np.testing.assert_allclose(big, [1j * a_sat, -a_sat], rtol=1e-15)


def test_real_input_and_zero() -> None:
    y = saleh_amplifier(np.array([0.0, -0.5]), *TWT)
    assert y.dtype == np.complex128
    assert y[0] == 0
    assert math.degrees(np.angle(y[1])) == pytest.approx(
        -180 + math.degrees(TWT[2] * 0.25 / (1 + TWT[3] * 0.25))
    )
    assert rapp_amplifier([], 1.0, 1.0, 1.0).size == 0


@pytest.mark.parametrize(
    "params",
    [
        (0.0, 1.0, 1.0, 1.0),
        (1.0, -1.0, 1.0, 1.0),
        (1.0, 1.0, 1.0, -1.0),
        (1.0, 1.0, math.inf, 1.0),
        (True, 1.0, 1.0, 1.0),
    ],
)
def test_saleh_bad_arguments(params: tuple[float, float, float, float]) -> None:
    with pytest.raises(ValueError):
        saleh_amplifier([1.0], *params)


@pytest.mark.parametrize(
    "params", [(0.0, 1.0, 1.0), (1.0, -1.0, 1.0), (1.0, 1.0, 0.0), (1.0, 1.0, math.nan)]
)
def test_rapp_bad_arguments(params: tuple[float, float, float]) -> None:
    with pytest.raises(ValueError):
        rapp_amplifier([1.0], *params)


def test_two_dimensional_samples_are_rejected() -> None:
    with pytest.raises(ValueError):
        rapp_amplifier([[1.0]], 1.0, 1.0, 1.0)
    with pytest.raises(ValueError):
        saleh_amplifier([[1.0]], *TWT)


GH = (8.1081, 1.5413, 6.5202, -0.0718, 4.6645, 2.0965, 10.88, -0.003)


def test_am_am_pm_reads_the_ghorbani_curves_back() -> None:
    x1, x2, x3, x4, y1, y2, y3, y4 = GH
    edges, x = _sweep(-30.0, 10.0, 0.5)
    r = am_am_pm(x, ghorbani_amplifier(x, *GH), edges)
    rad = 10 ** (r.levels_db / 20)
    a = x1 * rad**x2 / (1 + x3 * rad**x2) + x4 * rad
    np.testing.assert_allclose(r.gain_db, 20 * np.log10(a / rad), atol=1e-10)
    phi = y1 * rad**y2 / (1 + y3 * rad**y2) + y4 * rad
    np.testing.assert_allclose(r.phase_deg, np.degrees(phi), atol=1e-8)


def test_ghorbani_branches_meet_the_direct_form_either_side_of_r_1() -> None:
    x = np.array([1 - 1e-12, 1.0, 1 + 1e-12, 1.5, 40.0, 1e3]) * np.exp(0.7j)
    r = np.abs(x)
    x1, x2, x3, x4, y1, y2, y3, y4 = GH
    a = x1 * r**x2 / (1 + x3 * r**x2) + x4 * r
    phi = y1 * r**y2 / (1 + y3 * r**y2) + y4 * r
    np.testing.assert_allclose(ghorbani_amplifier(x, *GH), x / r * a * np.exp(1j * phi), rtol=1e-14)


def test_ghorbani_power_law_overflows_only_as_the_formula_does() -> None:
    # x3 = 0: A = 2 r^3 with no knee, past the doubles for r = 1e200 (exact 2e600), so the
    # output is not finite; at r = 1e-100 it is 2e-300
    y = ghorbani_amplifier([1e200, 1e-100], 2.0, 3.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0)
    assert not np.isfinite(y[0])
    assert y[1] == pytest.approx(2e-300, rel=1e-15, abs=0)


def test_a_negative_linear_term_turns_a_large_drive_by_pi() -> None:
    # A(100) = 1/(100^-1 + 1) - 0.1·100 < 0: the output is opposite the input
    y = ghorbani_amplifier([100j], 1.0, 1.0, 1.0, -0.1, 0.0, 1.0, 0.0, 0.0)
    assert y[0].imag == pytest.approx(1 / (0.01 + 1) - 10, rel=1e-15, abs=0)
    assert y[0].real == 0


def test_memory_polynomial_one_coefficient_is_a_complex_gain() -> None:
    x = np.array([0.3 - 0.1j, -2.0, 1j])
    assert memory_polynomial(x, [[0.5 + 0.25j]]).tolist() == (x * (0.5 + 0.25j)).tolist()


def test_memory_polynomial_one_column_is_memoryless() -> None:
    x = np.array([0.7 + 0.2j, -1.1j, 0.05, 1.4 - 0.9j])
    a = [[1.0 + 0.1j], [0.2 - 0.05j], [-0.3 + 0.02j]]
    r = np.abs(x)
    want = (x * a[0][0] + x * r * a[1][0]) + x * r * r * a[2][0]
    np.testing.assert_allclose(memory_polynomial(x, a), want, rtol=1e-15)


def test_memory_polynomial_is_causal() -> None:
    a = [[1.0, -0.2 + 0.1j, 0.05], [0.01j, 0.02, 0.0], [-0.1, 0.0, 0.03 - 0.01j]]
    x = np.exp(1j * np.arange(10.0)) * np.linspace(0.2, 1.5, 10)
    z = x.copy()
    z[6] += 0.5
    y, w = memory_polynomial(x, a), memory_polynomial(z, a)
    assert y[:6].tolist() == w[:6].tolist()
    assert np.all(y[6:9] != w[6:9])
    assert y[9] == w[9]


def test_memory_polynomial_takes_real_samples_and_rejects_bad_tables() -> None:
    assert memory_polynomial([-2.0], [[0.0], [1.0]]).tolist() == [-4 + 0j]
    for bad in ([1.0, 0.5], [[[1.0]]], [[1.0, 0.5], [0.1]], np.zeros((0, 2))):
        with pytest.raises(ValueError):
            memory_polynomial([1.0], bad)
    with pytest.raises(ValueError):
        memory_polynomial([[1.0]], [[1.0]])


def test_subnormal_samples() -> None:
    # ADR 0888: NumPy's complex x/r took 1/r, past the doubles for a subnormal r
    x = np.array([3 - 4j, 2j, -5 + 0j])  # exact |x|
    t = np.ldexp(x.real, -1070) + 1j * np.ldexp(x.imag, -1070)  # exact as subnormals
    y = ghorbani_amplifier(t, 2.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0)
    assert np.array_equal(y, 2 * t)
    y = rapp_amplifier(t, 1e300, 1e-30, 1.0)
    want = 1e-30 * x / np.abs(x)
    assert np.allclose(y, want, rtol=1e-14, atol=0)
