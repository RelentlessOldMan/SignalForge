"""Differential BPSK and QPSK: exact symbols, round trips under any constant phase and scale,
and the detector against the plain product on random samples (conventions: Differential PSK;
ADR 0770)."""

from __future__ import annotations

import math
from collections.abc import Callable

import numpy as np
import pytest

import signalforge as sf


def test_modulators_are_exact_quarter_turns() -> None:
    bits = sf.prbs(9, 510)
    s = sf.dbpsk_modulate(bits)
    assert s.dtype == np.complex128 and s.size == 511
    np.testing.assert_array_equal(s.real, np.concatenate(([1.0], (-1.0) ** np.cumsum(bits))))
    assert not s.imag.any() and not np.signbit(s.imag).any()
    q = sf.dqpsk_modulate(bits)
    assert q.dtype == np.complex128 and q.size == 256
    step = {(0, 0): 0, (0, 1): 1, (1, 1): 2, (1, 0): 3}
    p = np.concatenate(([0], np.cumsum([step[(a, b)] for a, b in bits.reshape(-1, 2)]) % 4))
    np.testing.assert_array_equal(q, np.array([1, 1j, -1, -1j])[p])
    for part in (q.real, q.imag):
        assert not np.signbit(part[part == 0]).any()
    assert sf.dbpsk_modulate([]).tolist() == [1] and sf.dqpsk_modulate([]).tolist() == [1]


@pytest.mark.parametrize("scale", [1.0, 2.0**-1070, 2.0**1000, 3e-310, 7e300])
def test_round_trip_under_any_phase_and_scale(scale: float) -> None:
    bits = sf.prbs(11, 2046)
    rng = np.random.default_rng(6)
    for phase in rng.uniform(-math.pi, math.pi, 5):
        turn = scale * np.exp(1j * phase)
        np.testing.assert_array_equal(sf.dbpsk_demodulate(sf.dbpsk_modulate(bits) * turn), bits)
        np.testing.assert_array_equal(sf.dqpsk_demodulate(sf.dqpsk_modulate(bits) * turn), bits)


def test_only_the_phase_change_counts() -> None:
    # a slow phase drift and per-symbol amplitudes over 2^+-500 leave the decisions alone
    bits = sf.prbs(9, 510)
    rng = np.random.default_rng(7)
    for mod, demod in (
        (sf.dbpsk_modulate, sf.dbpsk_demodulate),
        (sf.dqpsk_modulate, sf.dqpsk_demodulate),
    ):
        s = mod(bits)
        drift = np.exp(0.3j * np.arange(s.size)) * 2.0 ** rng.integers(-500, 500, s.size)
        np.testing.assert_array_equal(demod(s * drift), bits)


def test_detector_against_the_plain_product() -> None:
    rng = np.random.default_rng(8)
    y = rng.standard_normal(4001) + 1j * rng.standard_normal(4001)
    z = y[1:] * np.conj(y[:-1])
    np.testing.assert_array_equal(sf.dbpsk_demodulate(y), (z.real < 0).astype(np.uint8))
    k = np.rint(np.angle(z) / (math.pi / 2)).astype(int) % 4
    pair = np.array([[0, 0], [0, 1], [1, 1], [1, 0]])[k].reshape(-1)
    np.testing.assert_array_equal(sf.dqpsk_demodulate(y), pair)
    for demod in (sf.dbpsk_demodulate, sf.dqpsk_demodulate):
        assert demod([1 + 1j]).dtype == np.uint8 and demod([1 + 1j]).size == 0


def test_ties_and_zeros() -> None:
    np.testing.assert_array_equal(sf.dqpsk_demodulate([1, 1 + 1j, 2j, -2 + 2j]), [0] * 6)
    np.testing.assert_array_equal(sf.dqpsk_demodulate([1, 1 - 1j]), [0, 0])
    np.testing.assert_array_equal(sf.dqpsk_demodulate([1j, complex(-0.0, -0.0), -1]), [0] * 4)
    np.testing.assert_array_equal(sf.dbpsk_demodulate([-1, complex(-0.0, 0.0), 1j]), [0, 0])


@pytest.mark.parametrize(
    "call",
    [
        lambda: sf.dbpsk_modulate([0, 2]),
        lambda: sf.dbpsk_modulate([[0, 1]]),
        lambda: sf.dqpsk_modulate([0, 1, 1]),
        lambda: sf.dqpsk_modulate([0, 3]),
        lambda: sf.dbpsk_demodulate([]),
        lambda: sf.dqpsk_demodulate([]),
        lambda: sf.dbpsk_demodulate([1, complex(0, math.nan)]),
        lambda: sf.dqpsk_demodulate([1, complex(math.inf, 0)]),
        lambda: sf.dqpsk_demodulate([[1, 1]]),
    ],
)
def test_bad_arguments_raise(call: Callable[[], object]) -> None:
    with pytest.raises(ValueError):
        call()
