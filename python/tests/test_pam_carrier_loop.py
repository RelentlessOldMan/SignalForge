"""Decision-directed 4-PAM and 8-PAM carrier tracking against the loop model (conventions:
Synchronization, Tracking loops; ADR 0940)."""

from __future__ import annotations

import math
from collections.abc import Callable

import numpy as np
import pytest
from numpy.typing import NDArray

import signalforge as sf

Loop = Callable[..., sf.CarrierRecovery]
CASES = [
    (sf.pam4_map, sf.pam4_carrier_tracking, sf.pam4_demap_hard, 2),
    (sf.pam8_map, sf.pam8_carrier_tracking, sf.pam8_demap_hard, 3),
]


def _rotated(
    mapper: Callable[..., NDArray[np.complex128]], k: int, nsym: int, theta0: float, omega: float
) -> tuple[NDArray[np.uint8], NDArray[np.complex128], NDArray[np.float64]]:
    bits = sf.prbs(15, k * nsym)
    theta = np.asarray(theta0 + omega * np.arange(nsym), dtype=np.float64)
    return bits, np.asarray(mapper(bits) * np.exp(1j * theta), dtype=np.complex128), theta


@pytest.mark.parametrize(("mapper", "loop", "demap", "k"), CASES)
def test_detector_is_energy_times_sine(
    mapper: Callable[..., NDArray[np.complex128]], loop: Loop, demap: object, k: int
) -> None:
    # each symbol decides its own level, so e = |s|^2 sin(theta - phi) exactly
    _, z, theta = _rotated(mapper, k, 300, 0.12, 0.0)
    r = loop(z, 0.05, 0.0)
    np.testing.assert_allclose(r.errors, np.abs(z) ** 2 * np.sin(theta - r.phases), atol=1e-14)


@pytest.mark.parametrize(("mapper", "loop", "demap", "k"), CASES)
def test_integrator_removes_the_lag(
    mapper: Callable[..., NDArray[np.complex128]], loop: Loop, demap: object, k: int
) -> None:
    omega = 0.004
    kp, ki = sf.pi_loop_gains(0.02, 1 / math.sqrt(2), 1.0)
    _, z, theta = _rotated(mapper, k, 4000, 0.1, omega)
    r = loop(z, kp, ki)
    np.testing.assert_allclose((theta - r.phases)[3000:], 0, rtol=0, atol=1e-8)
    np.testing.assert_allclose(np.diff(r.phases)[3000:], omega, rtol=1e-6)


@pytest.mark.parametrize(("mapper", "loop", "demap", "k"), CASES)
def test_tracks_through_noise_without_errors(
    mapper: Callable[..., NDArray[np.complex128]],
    loop: Loop,
    demap: Callable[..., NDArray[np.uint8]],
    k: int,
) -> None:
    # at Es/N0 28 dB the 8-PAM half spacing 1/sqrt21 is 7.7 noise deviations per part
    nsym = 3000
    bits, z, _ = _rotated(mapper, k, nsym, 0.1, 0.002)
    y = sf.awgn(z, 28.0, seed=7)
    kp, ki = sf.pi_loop_gains(0.02, 1 / math.sqrt(2), 1.0)
    r = loop(y, kp, ki)
    assert sf.bit_errors(bits[k * 300 :], demap(r.symbols[300:])).errors == 0


@pytest.mark.parametrize(("mapper", "loop", "demap", "k"), CASES)
def test_locks_a_multiple_of_pi_away(
    mapper: Callable[..., NDArray[np.complex128]], loop: Loop, demap: object, k: int
) -> None:
    _, z, _ = _rotated(mapper, k, 600, math.pi - 0.08, 0.0)
    r = loop(z, 0.1, 0.0)
    assert abs(r.phases[-1] + 0.08) < 1e-9


def test_levels_follow_the_hard_demapper() -> None:
    # 0 decides the inner positive level; 2/sqrt5, T4 and T6 decide the level outside them, and
    # T2 the level inside it (4 + (-1)(3), as pam8_demap_hard); 0.44, just past T2 = 0.4364,
    # decides 3
    r4 = sf.pam4_carrier_tracking([1j, 2 / math.sqrt(5) + 1j], 0.0, 0.0)
    np.testing.assert_array_equal(r4.errors, [1 / math.sqrt(5), 3 / math.sqrt(5)])
    t = [k / math.sqrt(21) for k in (2, 4, 6)]
    r8 = sf.pam8_carrier_tracking([1j] + [v + 1j for v in t] + [-t[2] + 1j, 0.44 + 1j], 0.0, 0.0)
    want = [m / math.sqrt(21) for m in (1, 1, 5, 7, -7, 3)]
    np.testing.assert_allclose(r8.errors, want, rtol=1e-15)


@pytest.mark.parametrize("loop", [sf.pam4_carrier_tracking, sf.pam8_carrier_tracking])
def test_empty(loop: Loop) -> None:
    r = loop([], 0.1, 0.01)
    assert r.symbols.size == 0 and r.phases.size == 0 and r.errors.size == 0


@pytest.mark.parametrize("loop", [sf.pam4_carrier_tracking, sf.pam8_carrier_tracking])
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
def test_bad_arguments_raise(loop: Loop, bad: dict[str, object]) -> None:
    args: dict[str, object] = {"symbols": [0.5, -0.5], "kp": 0.1, "ki": 0.01} | bad
    with pytest.raises(ValueError):
        loop(**args)
