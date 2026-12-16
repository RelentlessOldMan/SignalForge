"""Decision-directed BPSK carrier tracking against its definition and the loop model (conventions:
Synchronization, Tracking loops; ADR 0923)."""

from __future__ import annotations

import math

import numpy as np
import pytest
from numpy.typing import NDArray

import signalforge as sf


def _rotated(
    nsym: int, theta0: float, omega: float, amp: float = 1.0
) -> tuple[NDArray[np.complex128], NDArray[np.float64]]:
    k = np.arange(nsym)
    theta = np.asarray(theta0 + omega * k, dtype=np.float64)
    z = amp * sf.bpsk_map(sf.prbs(15, nsym)) * np.exp(1j * theta)
    return np.asarray(z, dtype=np.complex128), theta


@pytest.mark.parametrize(("amp", "kp"), [(1.0, 0.1), (2.0, 0.05)])
def test_proportional_lag_is_exact(amp: float, kp: float) -> None:
    omega = 0.01
    z, theta = _rotated(1000, 0.4, omega, amp)
    r = sf.bpsk_carrier_tracking(z, kp, 0.0)
    want = math.asin(omega / (amp * kp))
    np.testing.assert_allclose((theta - r.phases)[500:], want, rtol=0, atol=1e-9)


def test_integrator_removes_the_lag() -> None:
    omega = 0.01
    kp, ki = sf.pi_loop_gains(0.02, 1 / math.sqrt(2), 1.0)
    z, theta = _rotated(3000, 0.4, omega)
    r = sf.bpsk_carrier_tracking(z, kp, ki)
    np.testing.assert_allclose((theta - r.phases)[2000:], 0, rtol=0, atol=1e-9)
    np.testing.assert_allclose(np.diff(r.phases)[2000:], omega, rtol=1e-9)


def test_detector_is_amplitude_times_sine() -> None:
    z, theta = _rotated(200, 0.7, 0.0, 1.5)
    r = sf.bpsk_carrier_tracking(z, 0.05, 0.0)
    np.testing.assert_allclose(r.errors, 1.5 * np.sin(theta - r.phases), rtol=0, atol=1e-14)


def test_locks_a_multiple_of_pi_away() -> None:
    z, _ = _rotated(400, math.pi - 0.3, 0.0)
    r = sf.bpsk_carrier_tracking(z, 0.2, 0.0)
    assert abs(r.phases[-1] + 0.3) < 1e-12
    assert np.all(r.symbols.real[-50:] * sf.bpsk_map(sf.prbs(15, 400))[-50:] < 0)


def test_start_phase_at_lock_leaves_no_error() -> None:
    z, _ = _rotated(50, 0.2, 0.0)
    r = sf.bpsk_carrier_tracking(z, 0.3, 0.0, phase=0.2)
    np.testing.assert_allclose(r.errors, 0, atol=1e-14)
    np.testing.assert_allclose(r.phases, 0.2, atol=1e-14)
    np.testing.assert_allclose(r.symbols, z * np.exp(-0.2j), atol=1e-15)


def test_zero_real_part_decides_plus_one() -> None:
    r = sf.bpsk_carrier_tracking([0.5j, -0.5j], 0.0, 0.0)
    np.testing.assert_array_equal(r.errors, [0.5, -0.5])


def test_negative_real_part_flips_the_error() -> None:
    r = sf.bpsk_carrier_tracking([complex(-1, 0.25), complex(1, 0.25)], 0.0, 0.0)
    np.testing.assert_array_equal(r.errors, [-0.25, 0.25])


def test_empty() -> None:
    r = sf.bpsk_carrier_tracking([], 0.1, 0.01)
    assert r.symbols.size == 0 and r.phases.size == 0 and r.errors.size == 0


@pytest.mark.parametrize(
    "kwargs",
    [
        {"kp": -0.1},
        {"ki": -0.1},
        {"kp": math.nan},
        {"ki": math.inf},
        {"phase": math.inf},
        {"symbols": [1.0, math.nan]},
        {"symbols": [[1.0, -1.0]]},
    ],
)
def test_bad_arguments(kwargs: dict[str, object]) -> None:
    args: dict[str, object] = {"symbols": [1.0, -1.0], "kp": 0.1, "ki": 0.01} | kwargs
    with pytest.raises(ValueError):
        sf.bpsk_carrier_tracking(**args)  # type: ignore[arg-type]
