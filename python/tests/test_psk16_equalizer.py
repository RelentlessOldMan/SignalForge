"""16-PSK decisions in the LMS, RLS and decision-feedback equalizers, and the pi/8 step of the
pilots' slip correction (conventions: Synchronization, LMS equalizer, Decision-feedback
equalizer; ADR 0785)."""

from __future__ import annotations

import cmath
import math
from typing import Any

import numpy as np
from numpy.typing import NDArray

import signalforge as sf


def _psk16(seed: int, n: int) -> NDArray[np.complex128]:
    rng = np.random.default_rng(seed)
    return sf.psk16_map(rng.integers(0, 2, 4 * n).astype(np.uint8))


def _jump(a: NDArray[np.complex128], at: int, turn: float) -> NDArray[np.complex128]:
    # an exact turn from symbol `at` on: a multiple of pi/8 that 16-PSK decides with no error
    return a * np.where(np.arange(len(a)) >= at, cmath.exp(1j * turn), 1)


def test_decisions_follow_the_demapper() -> None:
    a = _psk16(3, 80)
    y = a * (1 + 0.01j)  # near the points, so each decides its own
    for r in (
        sf.lms_equalizer(y, [], 1, 0.0, decision="psk16"),
        sf.dfe_equalizer(y, [], 1, 0, 0.0, decision="psk16"),
    ):
        np.testing.assert_allclose(r.errors, a - y, rtol=0, atol=1e-15)


def test_decisions_are_the_mapped_hard_decisions() -> None:
    # off the points: the reference is psk16_map(psk16_demap_hard(y)) for every output
    y = np.exp(1j * np.linspace(-math.pi, math.pi, 201)) * 0.7
    r = sf.lms_equalizer(y, [], 1, 0.0, decision="psk16")
    np.testing.assert_array_equal(r.errors, sf.psk16_map(sf.psk16_demap_hard(y)) - y)


def test_rls_follows_the_dfe() -> None:
    a = _psk16(4, 120)
    x = np.convolve(a, [1, 0.2 - 0.1j])[: a.size]
    d = sf.dfe_equalizer(x, a[:40], 5, 0, 0.5, center=1, decision="psk16", forgetting=0.99)
    r = sf.rls_equalizer(x, a[:40], 5, 0.99, center=1, decision="psk16")
    np.testing.assert_allclose(r.symbols, d.symbols, rtol=0, atol=1e-12)
    assert np.all(sf.psk16_demap_hard(r.symbols[40:]) == sf.psk16_demap_hard(a[40:]))


def test_pilots_undo_a_pi_over_8_slip() -> None:
    a = _psk16(5, 60)
    x = _jump(a, 10, math.pi / 8)
    kw: dict[str, Any] = {"decision": "psk16", "phase_loop_gains": (0.0, 0.0)}
    plain = sf.dfe_equalizer(x, a[:10], 1, 0, 0.0, **kw)
    np.testing.assert_allclose(plain.symbols[10:], x[10:], rtol=0, atol=1e-15)  # unseen
    np.testing.assert_allclose(plain.errors[10:], 0, rtol=0, atol=1e-15)
    pilots = a[10 + 4 :: 5]  # outputs 14, 19, ...
    r = sf.dfe_equalizer(x, a[:10], 1, 0, 0.0, pilots=pilots, pilot_interval=5, **kw)
    # window 2: corrected after the second pilot, output 19
    np.testing.assert_allclose(r.symbols[:20], x[:20], rtol=0, atol=1e-15)
    np.testing.assert_allclose(r.symbols[20:], a[20:], rtol=0, atol=1e-14)
    r1 = sf.dfe_equalizer(
        x, a[:10], 1, 0, 0.0, pilots=pilots, pilot_interval=5, slip_window=1, **kw
    )
    np.testing.assert_allclose(r1.symbols[15:], a[15:], rtol=0, atol=1e-14)


def test_pilots_undo_larger_slips_in_steps_of_pi_over_8() -> None:
    a = _psk16(6, 40)
    for m in (-3, 2, 5):
        x = _jump(a, 8, m * math.pi / 8)
        r = sf.dfe_equalizer(
            x, a[:8], 1, 0, 0.0, decision="psk16", phase_loop_gains=(0.0, 0.0),
            pilots=a[8 + 2 :: 3], pilot_interval=3, slip_window=1,
        )  # fmt: skip
        np.testing.assert_allclose(r.symbols[11:], a[11:], rtol=0, atol=1e-14)


def test_phase_loop_tracks_through_an_echo() -> None:
    # Es/N0 32 dB, an echo and a slow rotation: no symbol errors once trained
    a = _psk16(7, 3000)
    x = np.convolve(a, [1, 0.25 + 0.1j])[: a.size] * np.exp(0.002j * np.arange(a.size))
    y = sf.awgn(x, 32.0, seed=9)
    r = sf.dfe_equalizer(
        y, a[:200], 5, 1, 0.05, center=1, decision="psk16", phase_loop_gains=(0.02, 0.0002)
    )
    assert np.all(sf.psk16_demap_hard(r.symbols[200:]) == sf.psk16_demap_hard(a[200:]))
    # the 8-PSK decision on the same symbols goes wrong
    r8 = sf.dfe_equalizer(
        y, a[:200], 5, 1, 0.05, center=1, decision="psk8", phase_loop_gains=(0.02, 0.0002)
    )
    assert np.mean(sf.psk16_demap_hard(r8.symbols[200:]) != sf.psk16_demap_hard(a[200:])) > 0.01
