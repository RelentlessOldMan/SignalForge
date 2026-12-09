"""AM, FM, PM and single-sideband AM at complex baseband and their demodulators (conventions:
Analog modulation; ADRs 0764 and 0765)."""

from __future__ import annotations

import math

import numpy as np
import pytest

import signalforge as sf

RNG = np.random.default_rng(764)
MSG = RNG.uniform(-1.0, 1.0, 200)


@pytest.mark.parametrize("mu", [0.1, 0.5, 0.99])
@pytest.mark.parametrize("phase", [0.0, 0.7, -2.9, math.pi])
def test_am_round_trip_whatever_the_carrier_phase(mu: float, phase: float) -> None:
    y = sf.am_modulate(MSG, mu)
    assert y.dtype == np.complex128
    assert np.array_equal(y.imag, np.zeros(MSG.size))
    np.testing.assert_array_equal(y.real, 1.0 + mu * MSG)
    got = sf.am_demodulate(y * np.exp(1j * phase), mu)
    np.testing.assert_allclose(got, MSG, rtol=0, atol=1e-14)


def test_am_demodulate_folds_overmodulation() -> None:
    y = sf.am_modulate([-3.0, 0.5], 0.8)
    assert y[0].real == pytest.approx(-1.4, rel=1e-15, abs=0)
    got = sf.am_demodulate(y, 0.8)
    assert got[0] == pytest.approx(0.5, rel=1e-14, abs=1e-15)  # |-1.4| - 1 = 0.4, over 0.8
    assert got[1] == pytest.approx(0.5, rel=1e-15, abs=0)


@pytest.mark.parametrize(("fd", "fs"), [(100.0, 1000.0), (3.0, 48000.0), (0.45, 1.0)])
def test_fm_round_trip(fd: float, fs: float) -> None:
    y = sf.fm_modulate(MSG, fd, fs)
    np.testing.assert_allclose(np.abs(y), 1.0, rtol=0, atol=1e-15)
    np.testing.assert_allclose(sf.fm_demodulate(y, fd, fs), MSG, rtol=0, atol=1e-12)


def test_fm_constant_is_a_tone() -> None:
    n = np.arange(1, 65)
    y = sf.fm_modulate(np.full(64, 0.75), 200.0, 1000.0)
    want = np.exp(2j * np.pi * 0.75 * 200.0 / 1000.0 * n)
    np.testing.assert_allclose(y, want, rtol=0, atol=1e-13)


def test_fm_first_sample() -> None:
    # one eighth of a cycle: x[0] r = 0.5 * 0.25
    y = sf.fm_modulate([0.5], 1.0, 4.0)
    assert y[0] == pytest.approx(np.exp(0.25j * np.pi), rel=0, abs=1e-16)


def test_fm_demodulates_a_frequency_offset_and_ignores_the_carrier_phase() -> None:
    n = np.arange(100)
    y = 2.5 * np.exp(1j * (2 * np.pi * 37.0 / 1000.0 * n + 1.1))
    got = sf.fm_demodulate(y, 50.0, 1000.0)
    np.testing.assert_allclose(got[1:], 37.0 / 50.0, rtol=0, atol=1e-12)
    assert got[0] == pytest.approx(1.1 / (2 * np.pi) / (50.0 / 1000.0), rel=1e-14, abs=0)


@pytest.mark.parametrize("k", [-1070, -600, 0, 600, 1000])
def test_fm_rate_and_sample_rate_scale_together_exactly(k: int) -> None:
    fd, fs = math.ldexp(100.0, k), math.ldexp(1024.0, k)
    want = sf.fm_modulate(MSG, 100.0, 1024.0)
    assert np.array_equal(sf.fm_modulate(MSG, fd, fs), want)
    assert np.array_equal(sf.fm_demodulate(want, fd, fs), sf.fm_demodulate(want, 100.0, 1024.0))


@pytest.mark.parametrize("k", [-1000, -20, 20, 1000, 1023])
def test_fm_and_pm_demodulate_scale_free_by_powers_of_2(k: int) -> None:
    # only the angles matter; each sample is scaled by a power of 2 before the product
    y = sf.fm_modulate(MSG, 100.0, 1000.0)
    scaled = np.ldexp(y.real, k) + 1j * np.ldexp(y.imag, k)
    assert np.array_equal(
        sf.fm_demodulate(scaled, 100.0, 1000.0), sf.fm_demodulate(y, 100.0, 1000.0)
    )
    assert np.array_equal(sf.pm_demodulate(scaled, 1.0), sf.pm_demodulate(y, 1.0))


def test_fm_phase_is_reduced_exactly() -> None:
    # 2^60 cycles is a whole number: without the exact remainder 2 pi 2^60 would be meaningless
    y = sf.fm_modulate([2.0**62, 2.0**62, -(2.0**63), 0.5], 0.25, 1.0)
    assert y[0] == 1 and y[1] == 1 and y[2] == 1
    assert y[3] == pytest.approx(np.exp(0.25j * np.pi), rel=0, abs=1e-16)


@pytest.mark.parametrize("k", [0.3, 1.0, 3.0])
def test_pm_round_trip(k: float) -> None:
    y = sf.pm_modulate(MSG, k)
    np.testing.assert_allclose(y, np.exp(1j * k * MSG), rtol=0, atol=1e-15)
    np.testing.assert_allclose(sf.pm_demodulate(y, k), MSG, rtol=0, atol=1e-15)


def test_pm_demodulate_range_and_zeros() -> None:
    y = np.array([-1 + 0j, complex(-1, -0.0), 0j, complex(-0.0, -0.0), -2j])
    got = sf.pm_demodulate(y, 2.0)
    assert got.tolist() == [math.pi / 2, math.pi / 2, 0.0, 0.0, -math.pi / 4]


def test_fm_demodulate_zero_samples_and_half_turns() -> None:
    got = sf.fm_demodulate([0.6 + 0.8j, 0, 1j, complex(-0.0, -0.0), -1], 1.0, 4.0)
    assert got[1:].tolist() == [0.0, 0.0, 0.0, 0.0]
    assert sf.fm_demodulate([-1.0, 1.0, complex(-1.0, -0.0)], 1.0, 2.0).tolist() == [1.0] * 3


def test_empty() -> None:
    for f in (sf.am_modulate, sf.am_demodulate, sf.pm_modulate, sf.pm_demodulate):
        assert f([], 1.0).size == 0
    for g in (sf.fm_modulate, sf.fm_demodulate):
        assert g([], 1.0, 1.0).size == 0


def test_rejects_bad_arguments() -> None:
    for mod in (sf.am_modulate, sf.pm_modulate):
        for bad in (0.0, -1.0, math.inf, math.nan, True, "1"):
            with pytest.raises(ValueError):
                mod([0.5], bad)  # type: ignore[arg-type]
        for msg in ([1.0, math.nan], [math.inf], [[0.5]], [0.5 + 1j], ["a"], [True]):
            with pytest.raises(ValueError):
                mod(msg, 1.0)
    for demod in (sf.am_demodulate, sf.pm_demodulate):
        for bad in (0.0, -1.0, math.inf, math.nan):
            with pytest.raises(ValueError):
                demod([1.0], bad)
        for x in ([1.0, math.nan], [complex(1, math.inf)], [[1.0]], ["a"]):
            with pytest.raises(ValueError):
                demod(x, 1.0)
    for fm in (sf.fm_modulate, sf.fm_demodulate):
        for fd, fs in (
            (0.0, 1.0),
            (1.0, 0.0),
            (-1.0, 1.0),
            (math.inf, 1.0),
            (1.0, math.nan),
            (1e308, 1e-10),
            (5e-324, 10.0),
        ):
            with pytest.raises(ValueError):
                fm([1.0], fd, fs)
        for x in ([math.nan], [[1.0]], ["a"]):
            with pytest.raises(ValueError):
                fm(x, 1.0, 1.0)
    with pytest.raises(ValueError):
        sf.fm_modulate([0.5j], 1.0, 1.0)


def test_past_the_doubles() -> None:
    with pytest.raises(ValueError, match="past the doubles"):
        sf.am_modulate([1e10], 1e300)
    with pytest.raises(ValueError, match="past the doubles"):
        sf.am_demodulate([1e308], 1e-10)
    with pytest.raises(ValueError, match="past the doubles"):
        sf.fm_modulate([1e308, 1e308], 1.0, 1.0)
    with pytest.raises(ValueError, match="past the doubles"):
        sf.fm_demodulate([1j], 1e-300, 1e10)
    with pytest.raises(ValueError, match="past the doubles"):
        sf.pm_modulate([1e10], 1e300)
    with pytest.raises(ValueError, match="past the doubles"):
        sf.pm_demodulate([1j], 1e-310)


@pytest.mark.parametrize("n", [16, 17, 200])
def test_ssb_keeps_one_sideband(n: int) -> None:
    x = MSG[:n]
    up, lo = sf.ssb_modulate(x), sf.ssb_modulate(x, "lower")
    assert np.array_equal(lo, np.conj(up))
    np.testing.assert_allclose(up.real, x, rtol=0, atol=1e-14)
    k = np.fft.fftfreq(n)
    k[np.abs(k) == 0.5] = 0.0  # the half-rate bin is kept, weight 1
    big = np.max(np.abs(np.fft.fft(x)))
    assert np.max(np.abs(np.fft.fft(up)[k < 0])) <= 1e-13 * big
    assert np.max(np.abs(np.fft.fft(lo)[k > 0])) <= 1e-13 * big


def test_ssb_tone_moves_to_one_side() -> None:
    m = np.arange(32)
    up = sf.ssb_modulate(np.cos(2 * np.pi * 5 * m / 32))
    np.testing.assert_allclose(up, np.exp(2j * np.pi * 5 * m / 32), rtol=0, atol=1e-14)


@pytest.mark.parametrize("phase", [0.0, 0.4, -2.9, math.pi])
@pytest.mark.parametrize("sideband", ["upper", "lower"])
def test_ssb_coherent_round_trip(phase: float, sideband: str) -> None:
    y = sf.ssb_modulate(MSG, sideband) * np.exp(1j * phase)
    np.testing.assert_allclose(sf.ssb_demodulate(y, phase), MSG, rtol=0, atol=1e-14)
    assert np.array_equal(sf.ssb_demodulate(y), y.real)


def test_ssb_empty_and_bad_arguments() -> None:
    assert sf.ssb_modulate([]).size == 0
    assert sf.ssb_demodulate([], 1.0).size == 0
    for bad in ("middle", "Upper", ""):
        with pytest.raises(ValueError):
            sf.ssb_modulate([1.0], bad)
    for msg in ([1.0, math.nan], [math.inf], [[0.5]], [0.5j]):
        with pytest.raises(ValueError):
            sf.ssb_modulate(msg)
    for phase in (math.nan, math.inf):
        with pytest.raises(ValueError):
            sf.ssb_demodulate([1.0], phase)
    with pytest.raises(ValueError):
        sf.ssb_demodulate([complex(1, math.nan)])
    big = 0.9 * np.finfo(float).max
    with pytest.raises(ValueError, match="past the doubles"):
        sf.ssb_modulate(np.where(np.arange(64) < 32, big, -big))
    with pytest.raises(ValueError, match="past the doubles"):
        sf.ssb_demodulate([complex(big, big)], math.pi / 4)


@pytest.mark.parametrize("mu", [0.05, 0.3, 0.8, 1.0])
@pytest.mark.parametrize("phase", [0.0, 1.3])
def test_am_depth_of_a_tone_is_its_index(mu: float, phase: float) -> None:
    x = np.sin(2 * np.pi * np.arange(400) / 40)  # reaches +-1 exactly at quarter periods
    y = sf.am_modulate(x, mu) * np.exp(1j * phase)
    assert sf.am_depth(y) == pytest.approx(mu, rel=1e-14, abs=1e-15)


@pytest.mark.parametrize("k", [-1074 + 60, -500, 500, 1023])
def test_am_depth_scale_free_by_powers_of_2(k: int) -> None:
    y = sf.am_modulate(MSG, 0.5) * np.exp(0.4j)
    scaled = np.ldexp(y.real, k - 1) + 1j * np.ldexp(y.imag, k - 1)
    assert sf.am_depth(scaled) == sf.am_depth(y)


@pytest.mark.parametrize(("fd", "fs"), [(75e3, 1e6), (5.0, 48000.0), (0.2, 1.0)])
def test_fm_deviation_of_a_full_scale_message_is_the_deviation(fd: float, fs: float) -> None:
    x = np.sin(2 * np.pi * np.arange(400) / 40)
    y = sf.fm_modulate(x, fd, fs)
    assert sf.fm_deviation(y, fs) == pytest.approx(fd, rel=1e-12, abs=0)
    # a carrier offset and an amplitude change it only by the offset's own rounding, near
    # 1e-15 radians a sample, which at fd/fs = 1e-4 is 1e-12 of the deviation
    offset = 3.5 * y * np.exp(2j * np.pi * 0.01 * np.arange(400))
    assert sf.fm_deviation(offset, fs) == pytest.approx(fd, rel=1e-10, abs=0)


def test_fm_deviation_amplitude_free_exactly() -> None:
    y = sf.fm_modulate(MSG, 100.0, 1000.0)
    scaled = np.ldexp(y.real, 700) + 1j * np.ldexp(y.imag, 700)
    assert sf.fm_deviation(scaled, 1000.0) == sf.fm_deviation(y, 1000.0)


def test_depth_and_deviation_bad_arguments() -> None:
    for x in ([], [0.0, 0.0], [1.0, math.nan], [complex(1, math.inf)], [[1.0]], ["a"]):
        with pytest.raises(ValueError):
            sf.am_depth(x)
    for x in ([1.0], [1.0, 0.0], [1.0, math.nan], [[1.0, 1.0]]):
        with pytest.raises(ValueError):
            sf.fm_deviation(x, 1.0)
    for fs in (0.0, -1.0, math.inf, math.nan):
        with pytest.raises(ValueError):
            sf.fm_deviation([1.0, 1j], fs)
    assert sf.am_depth([2.0, 0.0]) == 1.0
    assert sf.fm_deviation([1.0, -1.0, complex(-1.0, -0.0)], 4.0) == 1.0


@pytest.mark.parametrize("k", [0.3, 2.5, 10.0])
@pytest.mark.parametrize("phase", [0.0, 2.9])
def test_pm_deviation_of_a_full_scale_message_is_its_deviation(k: float, phase: float) -> None:
    x = np.sin(2 * np.pi * np.arange(400) / 40)
    y = 0.25 * sf.pm_modulate(x, k) * np.exp(1j * phase)
    assert sf.pm_deviation(y) == pytest.approx(k, rel=1e-13, abs=0)


def test_pm_deviation_amplitude_free_exactly() -> None:
    y = sf.pm_modulate(MSG, 1.5)
    for s in (-1000, 700):
        scaled = np.ldexp(y.real, s) + 1j * np.ldexp(y.imag, s)
        assert sf.pm_deviation(scaled) == sf.pm_deviation(y)


def test_pm_deviation_bad_arguments() -> None:
    for x in ([], [1.0, 0.0], [1.0, math.nan], [complex(1, math.inf)], [[1.0]]):
        with pytest.raises(ValueError):
            sf.pm_deviation(x)
    assert sf.pm_deviation([1j]) == 0.0
    assert sf.pm_deviation([1.0, -1.0, 1.0]) == math.pi
