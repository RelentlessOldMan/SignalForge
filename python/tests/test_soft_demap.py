"""Soft demapping: the sign is the hard decision, QPSK's closed form, the bound against the exact
log-sum LLR, and scaling with the noise variance (conventions: Bits and symbols, Soft demapping)."""

from __future__ import annotations

import itertools
import math
from collections.abc import Callable

import numpy as np
import pytest

import signalforge as sf

Demap = Callable[[np.ndarray], np.ndarray]
SoftDemap = Callable[[np.ndarray, float], np.ndarray]
CASES = [
    (1, sf.bpsk_map, sf.bpsk_demap_hard, sf.bpsk_demap_llr),
    (2, sf.pam4_map, sf.pam4_demap_hard, sf.pam4_demap_llr),
    (3, sf.pam8_map, sf.pam8_demap_hard, sf.pam8_demap_llr),
    (2, sf.qpsk_map, sf.qpsk_demap_hard, sf.qpsk_demap_llr),
    (3, sf.psk8_map, sf.psk8_demap_hard, sf.psk8_demap_llr),
    (4, sf.qam16_map, sf.qam16_demap_hard, sf.qam16_demap_llr),
]


def _noisy(k: int, mapper: Demap, n0: float, seed: int) -> tuple[np.ndarray, np.ndarray]:
    bits = sf.prbs(11, k * 2047)
    return bits, sf.awgn(mapper(bits), 10 * math.log10(1 / n0), seed=seed, signal_power=1.0)


@pytest.mark.parametrize(("k", "mapper", "hard", "soft"), CASES)
def test_sign_is_the_hard_decision(k: int, mapper: Demap, hard: Demap, soft: SoftDemap) -> None:
    _, y = _noisy(k, mapper, 0.2, 1)
    llr = soft(y, 0.2)
    assert llr.shape == (k * y.size,)
    decided = hard(y)
    away = np.abs(llr) > 1e-9  # off the decision boundaries
    np.testing.assert_array_equal((llr < 0)[away], decided[away] == 1)


@pytest.mark.parametrize(("k", "mapper", "hard", "soft"), CASES)
def test_within_the_bound_of_the_exact_llr(
    k: int, mapper: Demap, hard: Demap, soft: SoftDemap
) -> None:
    n0 = 0.3
    points = mapper(((np.arange(1 << k)[:, None] >> np.arange(k - 1, -1, -1)) & 1).reshape(-1))
    _, y = _noisy(k, mapper, n0, 2)
    metric = -(np.abs(y[:, None] - points[None, :]) ** 2) / n0
    labels = np.arange(1 << k)
    exact = np.empty((y.size, k))
    for i in range(k):
        one = ((labels >> (k - 1 - i)) & 1) == 1
        exact[:, i] = np.logaddexp.reduce(metric[:, ~one], axis=1) - np.logaddexp.reduce(
            metric[:, one], axis=1
        )
    diff = np.abs(soft(y, n0) - exact.reshape(-1))
    assert diff.max() <= math.log((1 << k) / 2) + 1e-9
    if mapper in (sf.bpsk_map, sf.qpsk_map):
        assert diff.max() < 1e-9  # max-log is exact for BPSK and QPSK
    else:
        assert diff.max() > 1e-3  # and not for the others, 4-PAM and 8-PAM among them


def test_qpsk_closed_form_and_scaling() -> None:
    rng = np.random.default_rng(4)
    y = rng.standard_normal(100) + 1j * rng.standard_normal(100)
    llr = sf.qpsk_demap_llr(y, 0.7)
    np.testing.assert_allclose(llr[0::2], 2 * math.sqrt(2) * y.real / 0.7, rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(llr[1::2], 2 * math.sqrt(2) * y.imag / 0.7, rtol=1e-12, atol=1e-12)
    for soft in (sf.psk8_demap_llr, sf.qam16_demap_llr):
        np.testing.assert_allclose(soft(y, 2.0), soft(y, 1.0) / 2, rtol=1e-15)


def test_bpsk_closed_form_and_round_trip() -> None:
    rng = np.random.default_rng(5)
    y = rng.standard_normal(100) + 1j * rng.standard_normal(100)
    np.testing.assert_allclose(sf.bpsk_demap_llr(y, 0.7), 4 * y.real / 0.7, rtol=1e-14, atol=0)
    bits = sf.prbs(9, 511)
    s = sf.bpsk_map(bits)
    assert s.dtype == np.complex128
    np.testing.assert_array_equal(s.real, 1.0 - 2.0 * bits)
    assert not np.signbit(s.imag).any() and not s.imag.any()
    np.testing.assert_array_equal(sf.bpsk_demap_hard(s * np.exp(0.4j)), bits)
    np.testing.assert_array_equal(sf.bpsk_demap_hard([-0.0, 0.0, -5e-324]), [0, 0, 1])
    assert sf.bpsk_demap_hard(np.zeros(0)).dtype == np.uint8


def test_pam4_levels_decisions_and_qam16_axis() -> None:
    bits = sf.prbs(9, 1022)
    s = sf.pam4_map(bits)
    assert s.dtype == np.complex128 and s.size == 511
    b = bits.astype(np.int64)
    level = (1 - 2 * b[0::2]) * (3 - 2 * b[1::2])
    np.testing.assert_allclose(s.real, level / math.sqrt(5), rtol=2.3e-16, atol=0)
    assert not np.signbit(s.imag).any() and not s.imag.any()
    assert np.mean(np.abs(s) ** 2) == pytest.approx(1.0, rel=0.05, abs=0)
    np.testing.assert_array_equal(sf.pam4_demap_hard(s + 0.4 * s[::-1].real * 1j), bits)
    np.testing.assert_array_equal(
        sf.pam4_demap_hard([-0.0, 0.0, -5e-324, 2 / math.sqrt(5)]), [0, 1, 0, 1, 1, 1, 0, 0]
    )
    assert sf.pam4_demap_hard(np.zeros(0)).dtype == np.uint8
    # one axis of 16-QAM: at sqrt 2 times the amplitude and twice the noise, its I bits
    rng = np.random.default_rng(6)
    x = rng.standard_normal(300) + 1j * rng.standard_normal(300)
    qam_hard = sf.qam16_demap_hard(x).reshape(-1, 4)[:, :2].reshape(-1)
    near = np.abs(np.abs(x.real) - 2 / math.sqrt(10)) < 1e-9
    assert not near.any()
    np.testing.assert_array_equal(sf.pam4_demap_hard(math.sqrt(2) * x.real), qam_hard)
    qam_llr = sf.qam16_demap_llr(x, 0.3).reshape(-1, 4)[:, :2].reshape(-1)
    pam_llr = sf.pam4_demap_llr(math.sqrt(2) * x.real + 5j, 0.6)
    np.testing.assert_allclose(pam_llr, qam_llr, rtol=1e-12, atol=1e-12)


def test_pam4_monte_carlo_is_qam16_ber() -> None:
    eb_n0_db = 8.0
    bits = sf.prbs(23, 2 * 150_000)
    rx = sf.awgn(sf.pam4_map(bits), eb_n0_db + 10 * math.log10(2), seed=13, signal_power=1.0)
    wrong = sf.pam4_demap_hard(rx) != bits
    # about 2800 errors: 3 sigma is under 6 %
    assert wrong.mean() == pytest.approx(sf.qam16_ber_theory(eb_n0_db), rel=0.08, abs=0)


def test_pam8_levels_decisions_and_qam64_axis() -> None:
    bits = sf.prbs(9, 3 * 511)
    s = sf.pam8_map(bits)
    assert s.dtype == np.complex128 and s.size == 511
    b = bits.astype(np.int64)
    level = (1 - 2 * b[0::3]) * (4 + (1 - 2 * b[1::3]) * (3 - 2 * b[2::3]))
    np.testing.assert_allclose(s.real, level / math.sqrt(21), rtol=2.3e-16, atol=0)
    assert sorted(set(level.tolist())) == [-7, -5, -3, -1, 1, 3, 5, 7]
    assert not np.signbit(s.imag).any() and not s.imag.any()
    assert np.mean(np.abs(s) ** 2) == pytest.approx(1.0, rel=0.05, abs=0)
    np.testing.assert_array_equal(sf.pam8_demap_hard(s + 0.4 * s[::-1].real * 1j), bits)
    # Gray: neighbouring levels differ in one bit
    points = sf.pam8_map(((np.arange(8)[:, None] >> np.arange(2, -1, -1)) & 1).reshape(-1))
    order = np.argsort(points.real)
    assert all(bin(int(p) ^ int(q)).count("1") == 1 for p, q in itertools.pairwise(order))
    t2, t4, t6 = (k / math.sqrt(21) for k in (2, 4, 6))
    np.testing.assert_array_equal(
        sf.pam8_demap_hard([-0.0, 0.0, -5e-324, t2, t4, -t6, math.nextafter(t6, 0)]),
        [0, 1, 0, 0, 1, 0, 1, 1, 0, 0, 1, 0, 0, 0, 1, 1, 0, 0, 0, 0, 1],
    )
    assert sf.pam8_demap_hard(np.zeros(0)).dtype == np.uint8
    # one axis of 64-QAM: at sqrt 2 times the amplitude and twice the noise, its I bits
    rng = np.random.default_rng(7)
    x = rng.standard_normal(300) + 1j * rng.standard_normal(300)
    qam_hard = sf.qam64_demap_hard(x).reshape(-1, 6)[:, :3].reshape(-1)
    for k in (2, 4, 6):
        assert not (np.abs(np.abs(x.real) - k / math.sqrt(42)) < 1e-9).any()
    np.testing.assert_array_equal(sf.pam8_demap_hard(math.sqrt(2) * x.real), qam_hard)
    qam_llr = sf.qam64_demap_llr(x, 0.3).reshape(-1, 6)[:, :3].reshape(-1)
    pam_llr = sf.pam8_demap_llr(math.sqrt(2) * x.real + 5j, 0.6)
    np.testing.assert_allclose(pam_llr, qam_llr, rtol=1e-12, atol=1e-12)


def test_pam8_monte_carlo_is_qam64_ber() -> None:
    eb_n0_db = 12.0
    bits = sf.prbs(23, 3 * 150_000)
    rx = sf.awgn(sf.pam8_map(bits), eb_n0_db + 10 * math.log10(3), seed=14, signal_power=1.0)
    wrong = sf.pam8_demap_hard(rx) != bits
    # about 4300 errors: 3 sigma is under 5 %
    assert wrong.mean() == pytest.approx(sf.qam64_ber_theory(eb_n0_db), rel=0.08, abs=0)


@pytest.mark.parametrize(
    "call",
    [
        lambda: sf.pam8_map([0, 1]),
        lambda: sf.pam8_map([2, 0, 0]),
        lambda: sf.pam8_map([[0, 1, 0]]),
        lambda: sf.pam8_demap_hard([complex(1, math.nan)]),
        lambda: sf.pam8_demap_hard([[1.0]]),
        lambda: sf.pam8_demap_llr([1j], 0.0),
        lambda: sf.pam8_demap_llr([complex(math.inf, 0)], 1.0),
        lambda: sf.pam4_map([0, 1, 1]),
        lambda: sf.pam4_map([2, 0]),
        lambda: sf.pam4_map([[0, 1]]),
        lambda: sf.pam4_demap_hard([complex(1, math.nan)]),
        lambda: sf.pam4_demap_hard([[1.0]]),
        lambda: sf.pam4_demap_llr([1j], 0.0),
        lambda: sf.pam4_demap_llr([complex(math.nan, 0)], 1.0),
        lambda: sf.bpsk_map([0, 2]),
        lambda: sf.bpsk_map([[0, 1]]),
        lambda: sf.bpsk_demap_hard([complex(1, math.nan)]),
        lambda: sf.bpsk_demap_hard([[1.0]]),
        lambda: sf.bpsk_demap_llr([1j], 0.0),
        lambda: sf.bpsk_demap_llr([complex(math.nan, 0)], 1.0),
        lambda: sf.qpsk_demap_llr([[1j]], 1.0),
        lambda: sf.psk8_demap_llr([1j], -1.0),
        lambda: sf.qam16_demap_llr([1j], True),
        lambda: sf.qam16_demap_llr([complex(math.inf, 0)], 1.0),
    ],
)
def test_bad_arguments_raise(call: Callable[[], object]) -> None:
    with pytest.raises(ValueError):
        call()
