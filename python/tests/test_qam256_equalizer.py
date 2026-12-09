"""256-QAM decisions in the LMS, RLS and decision-feedback equalizers (conventions:
Synchronization, LMS equalizer, Decision-feedback equalizer; ADR 0788)."""

from __future__ import annotations

import math
from typing import Any

import numpy as np
import pytest
from numpy.typing import NDArray

import signalforge as sf


def _qam256(seed: int, n: int) -> NDArray[np.complex128]:
    rng = np.random.default_rng(seed)
    return sf.qam256_map(rng.integers(0, 2, 8 * n).astype(np.uint8))


def test_decisions_follow_the_demapper() -> None:
    a = _qam256(3, 300)
    y = a * (1 + 0.002j)  # near the points, so each decides its own
    for r in (
        sf.lms_equalizer(y, [], 1, 0.0, decision="qam256"),
        sf.dfe_equalizer(y, [], 1, 0, 0.0, decision="qam256"),
    ):
        np.testing.assert_allclose(r.errors, a - y, rtol=0, atol=1e-15)


def test_decisions_are_the_mapped_hard_decisions() -> None:
    # off the points, ties included: the reference is qam256_map(qam256_demap_hard(y))
    rng = np.random.default_rng(5)
    y = (rng.uniform(-1.4, 1.4, 2000) + 1j * rng.uniform(-1.4, 1.4, 2000)).astype(np.complex128)
    y[:6] = np.asarray([0, 5j, 8 + 3j, 4 + 5j, -2 + 7j, 3 - 14j]) / math.sqrt(170)
    r = sf.lms_equalizer(y, [], 1, 0.0, decision="qam256")
    np.testing.assert_array_equal(r.errors, sf.qam256_map(sf.qam256_demap_hard(y)) - y)


def test_rls_follows_the_dfe() -> None:
    a = _qam256(4, 200)
    x = np.convolve(a, [1, 0.2 - 0.1j])[: a.size]
    d = sf.dfe_equalizer(x, a[:60], 5, 0, 0.5, center=1, decision="qam256", forgetting=0.99)
    r = sf.rls_equalizer(x, a[:60], 5, 0.99, center=1, decision="qam256")
    np.testing.assert_allclose(r.symbols, d.symbols, rtol=0, atol=1e-12)
    assert np.all(sf.qam256_demap_hard(r.symbols[60:]) == sf.qam256_demap_hard(a[60:]))


def test_pilots_undo_a_quarter_turn() -> None:
    a = _qam256(5, 60)
    x = a * np.where(np.arange(a.size) >= 10, 1j, 1)  # exact: a quarter turn from symbol 10 on
    kw: dict[str, Any] = {"decision": "qam256", "phase_loop_gains": (0.0, 0.0)}
    plain = sf.dfe_equalizer(x, a[:10], 1, 0, 0.0, **kw)
    np.testing.assert_allclose(plain.symbols[10:], x[10:], rtol=0, atol=1e-15)  # unseen
    r = sf.dfe_equalizer(
        x, a[:10], 1, 0, 0.0, pilots=a[14::5], pilot_interval=5, slip_window=1, **kw
    )
    np.testing.assert_allclose(r.symbols[15:], a[15:], rtol=0, atol=1e-14)


def _symbol_errors(y: NDArray[np.complex128], a: NDArray[np.complex128]) -> int:
    wrong = sf.qam256_demap_hard(y) != sf.qam256_demap_hard(a)
    return int(np.sum(np.any(wrong.reshape(-1, 8), axis=1)))


def test_phase_loop_tracks_through_an_echo() -> None:
    # Es/N0 40 dB, an echo and a rotation of 0.002 rad a symbol: no symbol errors once trained
    a = _qam256(7, 3000)
    x = np.convolve(a, [1, 0.25 + 0.1j])[: a.size] * np.exp(0.002j * np.arange(a.size))
    y = sf.awgn(x, 40.0, seed=9)
    kw: dict[str, Any] = {"center": 1, "phase_loop_gains": (0.02, 0.0002)}
    r = sf.dfe_equalizer(y, a[:300], 5, 1, 0.05, decision="qam256", **kw)
    assert _symbol_errors(r.symbols[300:], a[300:]) == 0
    # the 64-QAM decision on the same symbols goes wrong, and so do the taps alone
    r64 = sf.dfe_equalizer(y, a[:300], 5, 1, 0.05, decision="qam64", **kw)
    assert _symbol_errors(r64.symbols[300:], a[300:]) > 30
    r0 = sf.dfe_equalizer(y, a[:300], 5, 1, 0.05, center=1, decision="qam256")
    assert _symbol_errors(r0.symbols[300:], a[300:]) > 1000


@pytest.mark.parametrize("bad", ["QAM256", "qam128", "qam256 "])
def test_bad_decision_names(bad: str) -> None:
    with pytest.raises(ValueError, match="decision"):
        sf.lms_equalizer([1, 1j], [], 1, 0.0, decision=bad)
