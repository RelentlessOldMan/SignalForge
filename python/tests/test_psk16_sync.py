"""psk16_phase_offset, psk16_block_phases and psk16_carrier_tracking (conventions:
Synchronization; ADR 0784)."""

from __future__ import annotations

import math

import numpy as np
import pytest
from numpy.typing import NDArray

import signalforge as sf


def _symbols(n: int, seed: int = 3) -> NDArray[np.complex128]:
    return sf.psk16_map(np.random.default_rng(seed).integers(0, 2, 4 * n))


@pytest.mark.parametrize("phi", [-0.19, -0.1, 0.0, 0.05, 0.19])
def test_phase_inside_range_is_exact(phi: float) -> None:
    assert sf.psk16_phase_offset(_symbols(60) * np.exp(1j * phi)) == pytest.approx(phi, abs=1e-12)


def test_phase_is_modulo_pi_over_8() -> None:
    z = _symbols(60)
    for m in range(-8, 9):
        got = sf.psk16_phase_offset(z * np.exp(1j * (0.1 + m * math.pi / 8)))
        assert got == pytest.approx(0.1, abs=1e-12)


def test_phase_range_edges() -> None:
    z = _symbols(60)
    # pi/16 is in the range and -pi/16 is not; a hair beyond either wraps
    assert sf.psk16_phase_offset(z * np.exp(1j * (math.pi / 16 + 1e-6))) == pytest.approx(
        -math.pi / 16 + 1e-6, abs=1e-12
    )
    assert sf.psk16_phase_offset(z * np.exp(1j * (-math.pi / 16 - 1e-6))) == pytest.approx(
        math.pi / 16 - 1e-6, abs=1e-12
    )


def test_scale_does_not_matter() -> None:
    z = _symbols(20) * np.exp(0.15j)
    for s in (1e-200, 1e-3, 1e150):
        assert sf.psk16_phase_offset(z * s) == pytest.approx(0.15, abs=1e-12)


def test_8psk_points_are_16psk_points() -> None:
    z = sf.psk8_map(sf.prbs(9, 3 * 40)) * np.exp(0.07j)
    assert sf.psk16_phase_offset(z) == pytest.approx(0.07, abs=1e-12)


def test_block_phases_follow_a_ramp_past_pi_over_16() -> None:
    n, b, w = 400, 20, 0.002  # 0.04 rad per block, under pi/16
    z = _symbols(n) * np.exp(1j * (0.1 + w * np.arange(n)))
    ph = sf.psk16_block_phases(z, b)
    mid = (np.arange(ph.size) * b + np.minimum(np.arange(ph.size) * b + b, n) - 1) / 2
    assert np.allclose(ph, 0.1 + w * mid, atol=1e-9)
    assert ph[-1] > 0.8  # unwrapped well past the first range, (-pi/16, pi/16]


def test_short_last_block() -> None:
    assert sf.psk16_block_phases(_symbols(45), 20).size == 3


@pytest.mark.parametrize("bad", [0, -1, 2.0, True])
def test_bad_block_size(bad: object) -> None:
    with pytest.raises(ValueError):
        sf.psk16_block_phases(_symbols(10), bad)  # type: ignore[arg-type]


@pytest.mark.parametrize("bad", [[], [1, math.nan], [[1, 1j]]])
def test_bad_symbols(bad: object) -> None:
    with pytest.raises(ValueError):
        sf.psk16_phase_offset(bad)  # type: ignore[arg-type]
    with pytest.raises(ValueError):
        sf.psk16_block_phases(bad, 2)  # type: ignore[arg-type]


def _rotated(
    nsym: int, theta0: float, omega: float
) -> tuple[NDArray[np.uint8], NDArray[np.complex128], NDArray[np.float64]]:
    bits = sf.prbs(15, 4 * nsym)
    theta = np.asarray(theta0 + omega * np.arange(nsym), dtype=np.float64)
    return bits, np.asarray(sf.psk16_map(bits) * np.exp(1j * theta), dtype=np.complex128), theta


def test_detector_is_zero_on_the_constellation() -> None:
    _, z, _ = _rotated(64, 0.0, 0.0)
    r = sf.psk16_carrier_tracking(z, 0.1, 0.01)
    np.testing.assert_allclose(r.errors, 0, rtol=0, atol=1e-15)
    np.testing.assert_allclose(r.phases, 0, rtol=0, atol=1e-14)


def test_detector_is_the_sine_of_the_phase_error() -> None:
    for theta in (-0.19, -0.05, 0.1, 0.19):
        _, z, _ = _rotated(32, theta, 0.0)
        r = sf.psk16_carrier_tracking(2.5 * z, 0.0, 0.0)
        np.testing.assert_allclose(r.errors, 2.5 * math.sin(theta), rtol=0, atol=1e-14)


def test_proportional_lag_is_exact() -> None:
    omega, kp = 0.005, 0.1
    _, z, theta = _rotated(1000, 0.05, omega)
    r = sf.psk16_carrier_tracking(z, kp, 0.0)
    # e = sin(theta - phi) for unit symbols, so the step kp*e = omega at the lag
    np.testing.assert_allclose((theta - r.phases)[500:], math.asin(omega / kp), rtol=0, atol=1e-9)


def test_integrator_removes_the_lag() -> None:
    omega = 0.002
    kp, ki = sf.pi_loop_gains(0.02, 1 / math.sqrt(2), 1.0)
    _, z, theta = _rotated(4000, 0.05, omega)
    r = sf.psk16_carrier_tracking(z, kp, ki)
    np.testing.assert_allclose((theta - r.phases)[3000:], 0, rtol=0, atol=1e-8)
    np.testing.assert_allclose(np.diff(r.phases)[3000:], omega, rtol=1e-6)


def test_tracks_through_noise_without_errors() -> None:
    # at Es/N0 30 dB the symbol error rate is below 1e-17 with perfect phase
    nsym = 3000
    bits, z, _ = _rotated(nsym, 0.08, 0.002)
    y = sf.awgn(z, 30.0, seed=7)
    kp, ki = sf.pi_loop_gains(0.02, 1 / math.sqrt(2), 1.0)
    r = sf.psk16_carrier_tracking(y, kp, ki)
    assert sf.bit_errors(bits[4 * 300 :], sf.psk16_demap_hard(r.symbols[300:])).errors == 0


def test_locks_to_a_multiple_of_pi_over_8() -> None:
    _, z, _ = _rotated(400, math.pi / 8 + 0.05, 0.0)
    r = sf.psk16_carrier_tracking(z, 0.1, 0.0)
    np.testing.assert_allclose(r.phases[-1], 0.05, atol=1e-9)


@pytest.mark.parametrize(
    "bad",
    [
        {"kp": -0.1},
        {"ki": math.nan},
        {"phase": math.inf},
        {"symbols": [1, complex(math.nan, 0)]},
        {"symbols": [[1, 1]]},
    ],
)
def test_bad_arguments_raise(bad: dict[str, object]) -> None:
    args: dict[str, object] = {"symbols": [1, 1j], "kp": 0.1, "ki": 0.01, "phase": 0.0} | bad
    with pytest.raises(ValueError):
        sf.psk16_carrier_tracking(**args)  # type: ignore[arg-type]
