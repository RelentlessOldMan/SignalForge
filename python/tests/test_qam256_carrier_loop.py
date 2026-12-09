"""256-QAM carrier loop (conventions: Synchronization, Tracking loops; ADR 0787)."""

from __future__ import annotations

import cmath
import math

import numpy as np
import pytest
from numpy.typing import NDArray

import signalforge as sf

R170 = math.sqrt(170.0)


def _rotated(
    nsym: int, theta0: float, omega: float
) -> tuple[NDArray[np.uint8], NDArray[np.complex128], NDArray[np.float64]]:
    bits = sf.prbs(15, 8 * nsym)
    theta = np.asarray(theta0 + omega * np.arange(nsym), dtype=np.float64)
    return bits, np.asarray(sf.qam256_map(bits) * np.exp(1j * theta), dtype=np.complex128), theta


def test_one_symbol_by_hand() -> None:
    # (15+15j)/sqrt170 turned 0.03 decides itself (0.1 would move it past a neighbour's edge):
    # e = |s|^2 sin(0.03), then phi = kp e + ki e
    z = (15 + 15j) / R170 * cmath.exp(0.03j)
    r = sf.qam256_carrier_tracking([z, z], 0.5, 0.1)
    e = 450 / 170 * math.sin(0.03)
    assert abs(r.errors[0] - e) < 1e-15
    assert abs(r.phases[1] - 0.6 * e) < 1e-15


def test_decisions_are_the_mapped_hard_decisions() -> None:
    # with the loop held still, e = d.re im - d.im re for d = qam256_map(qam256_demap_hard(z))
    rng = np.random.default_rng(4)
    z = (rng.uniform(-1.4, 1.4, 4000) + 1j * rng.uniform(-1.4, 1.4, 4000)).astype(np.complex128)
    # ties off the axes, where the error reads both decisions
    ties = [0, 5j, 8 + 3j, 4 + 5j, 2 + 7j, -3 + 6j, -12 + 10j, 14 - 1j, 1 - 8j]
    z[: len(ties)] = np.asarray(ties) / R170
    r = sf.qam256_carrier_tracking(z, 0.0, 0.0)
    d = sf.qam256_map(sf.qam256_demap_hard(z))
    np.testing.assert_array_equal(r.errors, d.real * z.imag - d.imag * z.real)
    np.testing.assert_array_equal(r.symbols, z)


def test_an_inner_point_decides_itself() -> None:
    # (3+5j)/sqrt170 turned 0.02: e = |s|^2 sin(0.02) with |s|^2 = 34/170
    z = np.asarray([(3 + 5j) / R170 * cmath.exp(0.02j)], dtype=np.complex128)
    e256 = sf.qam256_carrier_tracking(z, 0.0, 0.0).errors[0]
    assert abs(e256 - 34 / 170 * math.sin(0.02)) < 1e-15


def test_integrator_removes_the_lag() -> None:
    omega = 0.002
    kp, ki = sf.pi_loop_gains(0.01, 1 / math.sqrt(2), 1.0)
    _, z, theta = _rotated(6000, 0.03, omega)
    r = sf.qam256_carrier_tracking(z, kp, ki)
    np.testing.assert_allclose((theta - r.phases)[4000:], 0, rtol=0, atol=1e-8)
    np.testing.assert_allclose(np.diff(r.phases)[4000:], omega, rtol=1e-6)


def test_tracks_through_noise_without_errors() -> None:
    # at Es/N0 34 dB 256-QAM has a symbol error rate near 1e-7 with perfect phase
    nsym = 4000
    bits, z, _ = _rotated(nsym, 0.02, 0.0005)
    y = sf.awgn(z, 34.0, seed=7)
    kp, ki = sf.pi_loop_gains(0.005, 1 / math.sqrt(2), 1.0)
    r = sf.qam256_carrier_tracking(y, kp, ki)
    got = sf.qam256_demap_hard(r.symbols[500:])
    assert sf.bit_errors(bits[8 * 500 :], got).errors == 0


def test_locks_to_a_multiple_of_pi_over_2() -> None:
    _, z, _ = _rotated(600, math.pi / 2 + 0.03, 0.0)
    r = sf.qam256_carrier_tracking(z, 0.1, 0.0)
    np.testing.assert_allclose(r.phases[-1], 0.03, atol=1e-9)
    # turned a quarter, the symbols are still 256-QAM points
    np.testing.assert_allclose(
        sf.qam256_map(sf.qam256_demap_hard(r.symbols[-100:])), r.symbols[-100:], atol=1e-9
    )


def test_the_slope_is_the_amplitude() -> None:
    # e = A |s|^2 sin(theta) while every point decides itself, so the mean over the constellation
    # is A sin(theta): A = 1.02 and theta = 0.01 move no point past an edge
    bits = np.asarray([(m >> (7 - j)) & 1 for m in range(256) for j in range(8)], dtype=np.uint8)
    s = sf.qam256_map(bits)
    r = sf.qam256_carrier_tracking(1.02 * s * cmath.exp(0.01j), 0.0, 0.0)
    assert abs(float(np.mean(r.errors)) - 1.02 * math.sin(0.01)) < 1e-14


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
    args: dict[str, object] = {"symbols": [1, 1j], "kp": 0.1, "ki": 0.01} | bad
    with pytest.raises(ValueError):
        sf.qam256_carrier_tracking(args.pop("symbols"), args.pop("kp"), args.pop("ki"), **args)  # type: ignore[arg-type]
