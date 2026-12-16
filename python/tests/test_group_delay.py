"""Group delay: against a numerical phase derivative, cascades, flat Bessel delay, errors
(conventions: FIR filters and IIR filters, Group delay)."""

import numpy as np
import pytest

import signalforge as sf


def _phase_slope(response, f: np.ndarray, fs: float) -> np.ndarray:  # type: ignore[no-untyped-def]
    """-dphi/dw by a central difference of the phase, step 1e-6 of fs (independent check)."""
    d = 1e-6 * fs
    ratio = response(f + d) / response(f - d)
    return np.asarray(-np.angle(ratio) / (2 * np.pi * 2 * d / fs))


def test_fir_matches_the_phase_derivative() -> None:
    h = np.random.default_rng(3).standard_normal(17)
    f = np.linspace(10.0, 3990.0, 37)
    tau = sf.fir_group_delay(h, f, 8000)
    num = _phase_slope(lambda g: sf.fir_response(h, g, 8000), f, 8000.0)
    assert np.allclose(tau, num, rtol=0, atol=1e-5 * (1 + np.abs(num)))


def test_sos_matches_the_phase_derivative_and_cascades_add() -> None:
    s = sf.chebyshev1_lowpass(6, 1.0, 0.2, 1.0)
    f = np.linspace(0.001, 0.499, 41)
    tau = sf.sos_group_delay(s, f, 1)
    num = _phase_slope(lambda g: sf.sos_response(s, g, 1), f, 1.0)
    assert np.allclose(tau, num, rtol=0, atol=1e-5 * (1 + np.abs(num)))
    parts = sum(sf.sos_group_delay(s[i : i + 1], f, 1) for i in range(len(s)))
    assert np.allclose(tau, parts, rtol=1e-12, atol=1e-12)


def test_linear_phase_taps_delay_half_their_length() -> None:
    h = sf.fir_lowpass(41, 0.1, 1)
    tau = sf.fir_group_delay(h, np.linspace(0, 0.09, 10), 1)
    assert np.allclose(tau, 20, rtol=0, atol=1e-9)


def test_bessel_delay_is_flat_where_butterworth_is_not() -> None:
    f = np.linspace(0, 0.05, 11)
    bessel = sf.sos_group_delay(sf.bessel_lowpass(5, 0.05, 1), f, 1)
    butter = sf.sos_group_delay(sf.butterworth_lowpass(5, 0.05, 1), f, 1)
    assert np.max(np.abs(bessel[:6] / bessel[0] - 1)) < 0.01
    assert np.max(bessel) / np.min(bessel) < 1.03
    assert np.max(butter) / np.min(butter) > 1.3


def test_nan_only_at_the_zero() -> None:
    tau = sf.sos_group_delay([[1, 1, 0, 1, 0, 0]], [0.49, 0.5], 1)
    assert tau[0] == pytest.approx(0.5) and np.isnan(tau[1])


@pytest.mark.parametrize(
    "call",
    [
        lambda: sf.fir_group_delay([], [0.0], 1),
        lambda: sf.fir_group_delay([1.0], [np.nan], 1),
        lambda: sf.fir_group_delay([1.0], [[0.0]], 1),
        lambda: sf.fir_group_delay([1.0], [0.0], 0),
        lambda: sf.sos_group_delay([[1, 0, 0, 0, 0, 0]], [0.0], 1),
        lambda: sf.sos_group_delay([[1, 0, 0, 1, 0]], [0.0], 1),
        lambda: sf.sos_group_delay([[1, 0, 0, 1, 0, 0]], [1j], 1),
        lambda: sf.sos_group_delay([[1, 0, 0, 1, 0, 0]], [np.inf], 1),
    ],
)
def test_bad_arguments(call) -> None:  # type: ignore[no-untyped-def]
    with pytest.raises(ValueError):
        call()


@pytest.mark.parametrize("k", [1000, 1018, 1019])
def test_taps_near_the_largest_double(k: int) -> None:
    # ADR 0883: the sums overflowed and the delay came back NaN; scaling by 2^k is exact
    h = np.random.default_rng(3).integers(0, 9, 24) + 0.5
    f = np.array([0.01, 0.02, 0.05, 0.3])
    assert sf.fir_group_delay(h * 2.0**k, f, 1).tolist() == sf.fir_group_delay(h, f, 1).tolist()
    s = np.array([[h[0], h[1], h[2], 1.0, -0.5, 0.0]])
    big = s.copy()
    big[0, :3] *= 2.0**k
    assert sf.sos_group_delay(big, f, 1).tolist() == sf.sos_group_delay(s, f, 1).tolist()


def test_subnormal_taps() -> None:
    # ADR 0888: NumPy's complex quotient R/P took 1/P, past the doubles for a subnormal P
    h = np.array([8.0, 4.0, 2.0, -1.0, 3.0])
    f = np.array([0.0, 0.1, 0.3])
    t = np.ldexp(h, -1070)  # exact: whole multiples of 2^-1074
    assert sf.fir_group_delay(t, f, 1).tolist() == sf.fir_group_delay(h, f, 1).tolist()
    s = np.array([[8.0, 4.0, 2.0, 1.0, -0.5, 0.0]])
    st = s.copy()
    st[0, :3] = np.ldexp(s[0, :3], -1070)
    assert sf.sos_group_delay(st, f, 1).tolist() == sf.sos_group_delay(s, f, 1).tolist()
