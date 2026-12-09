"""Differential BPSK and QPSK: exact symbols, round trips under any constant phase and scale,
and the detector against the plain product on random samples (conventions: Differential PSK;
ADR 0770)."""

from __future__ import annotations

import itertools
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


def test_dbpsk_ber_theory_limits_and_fsk() -> None:
    assert sf.dbpsk_ber_theory(-math.inf) == 0.5
    assert sf.dbpsk_ber_theory(math.inf) == 0.0 and sf.dbpsk_ber_theory(5000.0) == 0.0
    curve = [sf.dbpsk_ber_theory(db) for db in np.arange(-10.0, 14.0, 0.5)]
    assert all(a > b for a, b in itertools.pairwise(curve))
    for db in (-6.0, 0.0, 7.0, 12.0):
        # binary noncoherent FSK needs twice the Eb/N0, and lies above coherent BPSK
        fsk = sf.fsk_ber_theory(db + 10 * math.log10(2), 2)
        assert sf.dbpsk_ber_theory(db) == pytest.approx(fsk, rel=1e-12, abs=0)
        assert sf.dbpsk_ber_theory(db) > sf.qpsk_ber_theory(db)
    with pytest.raises(ValueError):
        sf.dbpsk_ber_theory(math.nan)


def test_dbpsk_ber_monte_carlo() -> None:
    eb_n0_db = 5.0
    bits = sf.prbs(23, 250_000)
    rx = sf.awgn(sf.dbpsk_modulate(bits), eb_n0_db, seed=9, signal_power=1.0)
    rate = sf.bit_errors(bits, sf.dbpsk_demodulate(rx)).rate
    # about 5300 errors, though they come in pairs: 3 sigma is under 6 %
    assert rate == pytest.approx(sf.dbpsk_ber_theory(eb_n0_db), rel=0.08, abs=0)


def test_dqpsk_ber_theory_limits_and_dbpsk() -> None:
    assert sf.dqpsk_ber_theory(-math.inf) == pytest.approx(0.5, abs=1e-15)
    assert sf.dqpsk_ber_theory(math.inf) == 0.0 and sf.dqpsk_ber_theory(5000.0) == 0.0
    curve = [sf.dqpsk_ber_theory(db) for db in np.arange(-10.0, 20.0, 0.5)]
    assert all(a > b for a, b in itertools.pairwise(curve))
    for db in (3.0, 6.0, 10.0, 13.0):
        # about 2.3 dB behind DBPSK at high Eb/N0, so above it but below it 3 dB later
        assert sf.dbpsk_ber_theory(db) < sf.dqpsk_ber_theory(db) < sf.dbpsk_ber_theory(db - 3)
    with pytest.raises(ValueError):
        sf.dqpsk_ber_theory(math.nan)


def test_d8psk_theory_limits_and_order() -> None:
    assert sf.d8psk_ser_theory(-math.inf) == 7 / 8
    assert sf.d8psk_ber_theory(-math.inf) == 0.5
    assert sf.d8psk_ser_theory(math.inf) == 0.0 and sf.d8psk_ber_theory(math.inf) == 0.0
    assert sf.d8psk_ber_theory(5000.0) == 0.0
    curve = [sf.d8psk_ber_theory(db) for db in np.arange(-10.0, 20.0, 0.5)]
    assert all(a > b for a, b in itertools.pairwise(curve))
    for db in (4.0, 8.0, 12.0, 15.0):
        # about 3 dB behind coherent 8-PSK at high Eb/N0, so above it but below it 4 dB later
        assert sf.psk8_ber_theory(db) < sf.d8psk_ber_theory(db) < sf.psk8_ber_theory(db - 4)
        assert sf.dqpsk_ber_theory(db) < sf.d8psk_ber_theory(db)
        assert sf.d8psk_ser_theory(db) / 3 <= sf.d8psk_ber_theory(db) < sf.d8psk_ser_theory(db)
    # high Eb/N0: only the next step counts, one bit of three
    ber, ser = sf.d8psk_ber_theory(18.0), sf.d8psk_ser_theory(18.0)
    assert ber == pytest.approx(ser / 3, rel=1e-6, abs=0)
    for f in (sf.d8psk_ber_theory, sf.d8psk_ser_theory):
        with pytest.raises(ValueError):
            f(math.nan)


def test_d8psk_ber_and_ser_monte_carlo() -> None:
    eb_n0_db = 10.0
    bits = sf.prbs(23, 600_000)
    rx = sf.awgn(sf.d8psk_modulate(bits), eb_n0_db + 10 * math.log10(3), seed=12, signal_power=1.0)
    got = sf.d8psk_demodulate(rx)
    ser = np.mean(np.any(got.reshape(-1, 3) != bits.reshape(-1, 3), axis=1))
    # about 6700 bit errors and as many symbol errors, though they come in pairs
    assert sf.bit_errors(bits, got).rate == pytest.approx(
        sf.d8psk_ber_theory(eb_n0_db), rel=0.08, abs=0
    )
    assert ser == pytest.approx(sf.d8psk_ser_theory(eb_n0_db), rel=0.08, abs=0)


@pytest.mark.parametrize("pi4", [False, True])
def test_dqpsk_ber_monte_carlo(pi4: bool) -> None:
    eb_n0_db = 6.0
    bits = sf.prbs(23, 250_000)
    tx = sf.pi4_dqpsk_modulate(bits) if pi4 else sf.dqpsk_modulate(bits)
    rx = sf.awgn(tx, eb_n0_db + 10 * math.log10(2), seed=11, signal_power=1.0)
    got = sf.pi4_dqpsk_demodulate(rx) if pi4 else sf.dqpsk_demodulate(rx)
    # about 4300 errors, though they come in pairs and bursts
    assert sf.bit_errors(bits, got).rate == pytest.approx(
        sf.dqpsk_ber_theory(eb_n0_db), rel=0.08, abs=0
    )


def test_pi4_dqpsk_symbols_alternate_axes_and_diagonals() -> None:
    bits = sf.prbs(9, 510)
    s = sf.pi4_dqpsk_modulate(bits)
    assert s.dtype == np.complex128 and s.size == 256
    h = math.sqrt(0.5)
    step = {(0, 0): 1, (0, 1): 3, (1, 1): 5, (1, 0): 7}
    p = np.concatenate(([0], np.cumsum([step[(a, b)] for a, b in bits.reshape(-1, 2)]) % 8))
    table = np.array([1, h + h * 1j, 1j, -h + h * 1j, -1, -h - h * 1j, -1j, h - h * 1j])
    np.testing.assert_array_equal(s, table[p])
    assert (p[0::2] % 2 == 0).all() and (p[1::2] % 2 == 1).all()
    for part in (s.real, s.imag):
        assert not np.signbit(part[part == 0]).any()


@pytest.mark.parametrize("scale", [1.0, 2.0**-1070, 7e300])
def test_pi4_dqpsk_round_trip_drift_and_plain_product(scale: float) -> None:
    bits = sf.prbs(11, 2046)
    s = sf.pi4_dqpsk_modulate(bits)
    rng = np.random.default_rng(10)
    for phase in rng.uniform(-math.pi, math.pi, 3):
        np.testing.assert_array_equal(sf.pi4_dqpsk_demodulate(s * scale * np.exp(1j * phase)), bits)
    drift = np.exp(0.5j * np.arange(s.size)) * 2.0 ** rng.integers(-500, 500, s.size)
    np.testing.assert_array_equal(sf.pi4_dqpsk_demodulate(s * drift), bits)
    y = rng.standard_normal(1001) + 1j * rng.standard_normal(1001)
    z = y[1:] * np.conj(y[:-1])
    expected = np.stack((z.imag < 0, z.real < 0), axis=1).astype(np.uint8).reshape(-1)
    np.testing.assert_array_equal(sf.pi4_dqpsk_demodulate(y), expected)


@pytest.mark.parametrize(
    "call",
    [
        lambda: sf.pi4_dqpsk_modulate([1]),
        lambda: sf.pi4_dqpsk_modulate([0, 2]),
        lambda: sf.pi4_dqpsk_demodulate([]),
        lambda: sf.pi4_dqpsk_demodulate([1, complex(math.nan, 0)]),
    ],
)
def test_pi4_dqpsk_bad_arguments_raise(call: Callable[[], object]) -> None:
    with pytest.raises(ValueError):
        call()


def test_d8psk_symbols_follow_gray_steps() -> None:
    bits = sf.prbs(9, 510)
    s = sf.d8psk_modulate(bits)
    assert s.dtype == np.complex128 and s.size == 171
    label_step = {0: 0, 1: 1, 3: 2, 2: 3, 6: 4, 7: 5, 5: 6, 4: 7}
    steps = [label_step[4 * a + 2 * b + c] for a, b, c in bits.reshape(-1, 3)]
    p = np.concatenate(([0], np.cumsum(steps) % 8))
    h = math.sqrt(0.5)
    table = np.array([1, h + h * 1j, 1j, -h + h * 1j, -1, -h - h * 1j, -1j, h - h * 1j])
    np.testing.assert_array_equal(s, table[p])
    for part in (s.real, s.imag):
        assert not np.signbit(part[part == 0]).any()


@pytest.mark.parametrize("scale", [1.0, 2.0**-1070, 7e300])
def test_d8psk_round_trip_drift_and_psk8_decision(scale: float) -> None:
    bits = sf.prbs(11, 2046)
    s = sf.d8psk_modulate(bits)
    rng = np.random.default_rng(12)
    for phase in rng.uniform(-math.pi, math.pi, 3):
        np.testing.assert_array_equal(sf.d8psk_demodulate(s * scale * np.exp(1j * phase)), bits)
    drift = np.exp(0.2j * np.arange(s.size)) * 2.0 ** rng.integers(-500, 500, s.size)
    np.testing.assert_array_equal(sf.d8psk_demodulate(s * drift), bits)
    # the step is the 8-PSK decision on the plain product, away from the sector boundaries
    y = rng.standard_normal(1001) + 1j * rng.standard_normal(1001)
    z = y[1:] * np.conj(y[:-1])
    np.testing.assert_array_equal(sf.d8psk_demodulate(y), sf.psk8_demap_hard(z))


def test_d8psk_noise_free_decisions_survive_small_noise() -> None:
    bits = sf.prbs(15, 30_000)
    rx = sf.awgn(sf.d8psk_modulate(bits), 30.0, seed=13, signal_power=1.0)
    assert sf.bit_errors(bits, sf.d8psk_demodulate(rx)).errors == 0


@pytest.mark.parametrize(
    "call",
    [
        lambda: sf.d8psk_modulate([1, 0]),
        lambda: sf.d8psk_modulate([0, 2, 0]),
        lambda: sf.d8psk_demodulate([]),
        lambda: sf.d8psk_demodulate([1, complex(0, math.inf)]),
    ],
)
def test_d8psk_bad_arguments_raise(call: Callable[[], object]) -> None:
    with pytest.raises(ValueError):
        call()
