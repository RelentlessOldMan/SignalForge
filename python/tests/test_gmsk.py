"""GMSK: the modulator and its differential detector (conventions: Bits and symbols, GMSK;
ADRs 0861, 0862)."""

from __future__ import annotations

import math

import numpy as np
import pytest

from signalforge import gfsk_modulate, gmsk_demodulate, gmsk_modulate, msk_modulate


@pytest.mark.parametrize(("sps", "bt"), [(1, 0.3), (2, 0.5), (4, 0.25), (8, 0.3), (3, 0.05)])
def test_unit_amplitude_and_length(sps: int, bt: float) -> None:
    bits = np.random.default_rng(sps).integers(0, 2, 40)
    x = gmsk_modulate(bits, sps, bt)
    assert x.dtype == np.complex128
    assert x.size == 40 * sps
    assert np.allclose(np.abs(x), 1, atol=1e-14, rtol=0)


@pytest.mark.parametrize("sps", [1, 2, 4, 7])
def test_wide_filter_is_msk(sps: int) -> None:
    bits = np.random.default_rng(sps + 10).integers(0, 2, 60)
    # at BT = 1e6 the pulse leaks 1e-7 of a symbol; at 1e300 nothing
    assert np.max(np.abs(gmsk_modulate(bits, sps, 1e6) - msk_modulate(bits, sps))) < 1e-6
    assert np.max(np.abs(gmsk_modulate(bits, sps, 1e300) - msk_modulate(bits, sps))) < 1e-12


@pytest.mark.parametrize("bt", [0.25, 0.3, 0.5, 1.0])
def test_inverted_bits_conjugate(bt: float) -> None:
    bits = np.random.default_rng(3).integers(0, 2, 33)
    x = gmsk_modulate(bits, 4, bt)
    assert np.allclose(gmsk_modulate(1 - bits, 4, bt), x.conj(), atol=1e-12, rtol=0)


def test_by_hand() -> None:
    # one bit: 2q(0) = 1/2 at its centre, so the phase there is pi/4
    x = gmsk_modulate([1], 2, 0.3)
    assert abs(x[1] - complex(math.sqrt(0.5), math.sqrt(0.5))) < 1e-15
    # deep in a run of ones every symbol turns the phase a quarter turn
    y = gmsk_modulate(np.ones(40, np.int64), 4, 0.3)
    assert np.allclose(y[84:116] / y[80:112], 1j, atol=1e-13, rtol=0)
    assert gmsk_modulate([], 4, 0.3).size == 0


@pytest.mark.parametrize(
    ("bits", "sps", "bt", "name"),
    [
        ([1], 4, 0.0, "bt"),
        ([1], 4, -0.3, "bt"),
        ([1], 4, math.inf, "bt"),
        ([1], 4, math.nan, "bt"),
        ([1], 4, 1e308, "bt"),
        ([], 4, 1e308, "bt"),
        ([2], 4, 1e308, "bt"),
        ([1], 4, True, "bt"),
        ([1], 0, 0.3, "samples_per_symbol"),
        ([1, 2], 4, 0.3, "bits"),
    ],
)
def test_bad_arguments(bits: list[int], sps: int, bt: float, name: str) -> None:
    with pytest.raises(ValueError, match=name):
        gmsk_modulate(bits, sps, bt)


@pytest.mark.parametrize(("sps", "bt"), [(2, 0.5), (3, 0.3), (4, 0.3), (8, 0.25), (4, 0.2)])
def test_round_trip_any_gain_and_phase(sps: int, bt: float) -> None:
    bits = np.random.default_rng(sps).integers(0, 2, 200)
    x = gmsk_modulate(bits, sps, bt)
    assert np.array_equal(gmsk_demodulate(x, sps), bits)
    # the detector needs no phase reference and no gain
    assert np.array_equal(gmsk_demodulate(0.01 * np.exp(2.1j) * x, sps), bits)
    assert np.array_equal(gmsk_demodulate(msk_modulate(bits, sps), sps), bits)


def test_demodulate_by_hand() -> None:
    r = math.sqrt(0.5)
    x = [1, 1j, 1j, 1, -1, complex(r, -r), 1, 1]
    assert gmsk_demodulate(x, 2).tolist() == [1, 0, 1, 0]
    assert gmsk_demodulate(np.zeros(6), 3).tolist() == [0, 0]
    assert gmsk_demodulate(np.zeros(0, np.complex128), 2).size == 0


@pytest.mark.parametrize(
    ("samples", "sps", "name"),
    [
        ([1.0, 1.0], 1, "samples_per_symbol"),
        ([1.0, 1.0, 1.0], 2, "multiple"),
        ([1.0, math.inf], 2, "finite"),
        ([complex(1, math.nan), 1.0], 2, "finite"),
    ],
)
def test_demodulate_bad_arguments(samples: list[complex], sps: int, name: str) -> None:
    with pytest.raises(ValueError, match=name):
        gmsk_demodulate(samples, sps)


@pytest.mark.parametrize(("sps", "bt"), [(1, 0.3), (4, 0.5), (8, 0.25)])
def test_gfsk_at_half_is_gmsk(sps: int, bt: float) -> None:
    bits = np.random.default_rng(sps).integers(0, 2, 40)
    assert np.array_equal(gfsk_modulate(bits, sps, bt, 0.5), gmsk_modulate(bits, sps, bt))


@pytest.mark.parametrize(("sps", "bt", "h"), [(4, 0.5, 0.32), (2, 0.3, 0.7), (8, 0.25, 1.5)])
def test_gfsk_scales_the_phase(sps: int, bt: float, h: float) -> None:
    bits = np.random.default_rng(sps).integers(0, 2, 40)
    x = gfsk_modulate(bits, sps, bt, h)
    assert np.allclose(np.abs(x), 1, atol=1e-14, rtol=0)
    # the phase is GMSK's times 2h
    phase = np.unwrap(np.angle(gmsk_modulate(bits, sps, bt)))
    assert np.allclose(x, np.exp(2j * h * phase), atol=1e-12, rtol=0)


@pytest.mark.parametrize(("sps", "bt", "h"), [(4, 0.5, 0.32), (2, 0.3, 0.7), (8, 0.5, 0.25)])
def test_gfsk_detected_differentially(sps: int, bt: float, h: float) -> None:
    bits = np.random.default_rng(sps).integers(0, 2, 200)
    assert np.array_equal(gmsk_demodulate(gfsk_modulate(bits, sps, bt, h), sps), bits)


@pytest.mark.parametrize(
    ("sps", "bt", "h", "name"),
    [
        (4, 0.5, 0.0, "modulation_index"),
        (4, 0.5, -0.32, "modulation_index"),
        (4, 0.5, math.inf, "modulation_index"),
        (4, 0.5, math.nan, "modulation_index"),
        (4, 0.0, 0.32, "bt"),
        (4, 1e308, 0.32, "bt"),
        (0, 0.5, 0.32, "samples_per_symbol"),
    ],
)
def test_gfsk_bad_arguments(sps: int, bt: float, h: float, name: str) -> None:
    with pytest.raises(ValueError, match=name):
        gfsk_modulate([1, 0], sps, bt, h)


def test_gfsk_phase_overflow_rejected() -> None:
    # ADR 0865: where (pi h) N overflows the samples were NaN
    with pytest.raises(ValueError, match="modulation_index"):
        gfsk_modulate([1] * 8, 4, 0.5, 1e307)
    assert np.isfinite(gfsk_modulate([1] * 4, 4, 0.5, 1e307)).all()


@pytest.mark.parametrize("k", [-1000, -600, 600, 1000])
def test_demodulate_any_scale(k: int) -> None:
    # ADR 0880: the products overflowed to inf - inf or underflowed to 0
    r = math.sqrt(0.5)
    x = np.array([1, 1j, 1j, 1, -1, complex(r, -r), 1, 1]) * 2.0**k
    assert gmsk_demodulate(x, 2).tolist() == [1, 0, 1, 0]
    assert gmsk_demodulate([2.0**k, complex(2.0**k, 2.0**-k)], 2).tolist() == [1]
    # Im((1 + 2i) conj(1 + i)) = 2 - 1: both terms overflow, or both underflow
    assert gmsk_demodulate(np.array([1 + 1j, 1 + 2j]) * 2.0**k, 2).tolist() == [1]


@pytest.mark.parametrize("bt", [5e-324, 1e-310, 1e-300])
def test_narrow_filter_is_flat(bt: float) -> None:
    # ADR 0896: below bt 1e-309 the pulse's span 14/c overflowed (an OverflowError); every pulse is
    # 1/2 to within c, so the phase is pi h sum(a)/2 at every sample
    bits = [1, 0, 1, 1, 0, 1]
    assert np.max(np.abs(gmsk_modulate(bits, 3, bt) - np.exp(0.5j * np.pi))) < 1e-12
    want = np.exp(1j * np.pi * 0.32)
    assert np.max(np.abs(gfsk_modulate(bits, 3, bt, 0.32) - want)) < 1e-12
