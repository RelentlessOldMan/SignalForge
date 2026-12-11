"""The memory polynomial's least-squares fit (conventions: Channel, Amplifier models, Memory
polynomial fit; ADR 0797)."""

from __future__ import annotations

import math
from typing import Any

import numpy as np
import pytest

import signalforge as sf

RNG = np.random.default_rng(797)


def cplx(*shape: int) -> Any:
    return RNG.normal(size=shape) + 1j * RNG.normal(size=shape)


def column(x: Any, q: int, k: int) -> Any:
    """x[n - q] |x[n - q]|^k with a library power, 0 before the record."""
    x = np.asarray(x, dtype=complex)
    out = np.zeros(x.size, dtype=complex)
    out[q:] = x[: x.size - q] * np.abs(x[: x.size - q]) ** k
    return out


@pytest.mark.parametrize("seed", range(8))
def test_recovers_the_table_that_made_the_output(seed: int) -> None:
    rng = np.random.default_rng(seed)
    k, d = (int(v) for v in rng.integers(1, 5, size=2))
    x = rng.normal(size=80) + 1j * rng.normal(size=80)
    a = rng.normal(size=(k, d)) + 1j * rng.normal(size=(k, d))
    fit = sf.memory_polynomial_fit(x, sf.memory_polynomial(x, a), k, d)
    assert fit.shape == (k, d) and fit.dtype == np.complex128
    np.testing.assert_allclose(fit, a, rtol=1e-9, atol=1e-9)


def test_one_coefficient_by_hand() -> None:
    # a = sum conj(x) y / sum |x|^2 = (1 + 6)/5
    fit = sf.memory_polynomial_fit([1.0, 2.0], [1.0, 3.0], 1, 1)
    np.testing.assert_allclose(fit, [[1.4]], rtol=1e-15, atol=0)
    # complex: conj(1j)(2) + conj(1)(1j) = -2j + 1j = -1j over 2
    fit = sf.memory_polynomial_fit([1j, 1.0], [2.0, 1j], 1, 1)
    np.testing.assert_allclose(fit, [[-0.5j]], rtol=1e-15, atol=1e-16)


def test_two_delays_by_hand() -> None:
    # columns [2, 0, 0, 0, 0] and [0, 2, 0, 0, 0]: each coefficient 1/2
    fit = sf.memory_polynomial_fit([2.0, 0, 0, 0, 0], np.ones(5), 1, 2)
    np.testing.assert_allclose(fit, [[0.5, 0.5]], rtol=1e-15, atol=0)
    # orders 2, one delay, x = [1, 2, 3]: columns x and x|x|, y = x + x|x| fits [[1], [1]]
    fit = sf.memory_polynomial_fit([1.0, 2.0, 3.0], [2.0, 6.0, 12.0], 2, 1)
    np.testing.assert_allclose(fit, [[1.0], [1.0]], rtol=1e-14, atol=1e-14)


def test_the_residual_is_orthogonal_to_every_column() -> None:
    x, y = cplx(50), cplx(50)
    fit = sf.memory_polynomial_fit(x, y, 3, 3)
    residual = y - sf.memory_polynomial(x, fit)
    for q in range(3):
        for k in range(3):
            c = column(x, q, k)
            assert abs(np.vdot(c, residual)) <= 1e-12 * np.linalg.norm(c) * np.linalg.norm(y)


def test_no_table_fits_better() -> None:
    x = cplx(60)
    a = cplx(2, 3)
    y = sf.memory_polynomial(x, a) + 0.1 * cplx(60)
    fit = sf.memory_polynomial_fit(x, y, 2, 3)
    best = np.linalg.norm(y - sf.memory_polynomial(x, fit))
    assert best <= np.linalg.norm(y - sf.memory_polynomial(x, a))
    for _ in range(20):
        near = fit + 1e-3 * cplx(2, 3)
        assert best <= np.linalg.norm(y - sf.memory_polynomial(x, near))


def test_a_square_system_interpolates() -> None:
    x, y = cplx(6), cplx(6)
    fit = sf.memory_polynomial_fit(x, y, 2, 3)
    np.testing.assert_allclose(sf.memory_polynomial(x, fit), y, rtol=1e-10, atol=1e-10)


def test_real_samples_and_output_give_a_real_table() -> None:
    x = RNG.normal(size=40)
    y = np.tanh(x)
    fit = sf.memory_polynomial_fit(x, y, 3, 2)
    assert np.all(np.abs(fit.imag) <= 1e-14 * np.max(np.abs(fit)))


@pytest.mark.parametrize("p", [-300, 300])
def test_scaling_by_a_power_of_two_is_exact(p: int) -> None:
    x, a = cplx(40), cplx(3, 2)
    y = sf.memory_polynomial(x, a)
    s = 2.0**p
    want = a * 2.0 ** (-p * np.arange(3))[:, None]
    fit = sf.memory_polynomial_fit(x * s, y * s, 3, 2)
    np.testing.assert_allclose(fit, want, rtol=1e-12, atol=0)


def test_an_output_at_the_top_of_the_doubles() -> None:
    # a = 2^1023 by hand; the unscaled Q^H y would be sqrt(5) 2^1023, past the doubles
    fit = sf.memory_polynomial_fit([1.0] * 5, [2.0**1023] * 5, 1, 1)
    np.testing.assert_allclose(fit, [[2.0**1023]], rtol=1e-15, atol=0)


@pytest.mark.parametrize("p", [350, -370])
def test_envelopes_whose_powers_leave_the_doubles(p: int) -> None:
    # x = c [1, 2, 3], y = x (1 + t + t^2) with t = |x|/c: the table is [1, 1/c, 1/c^2] exactly,
    # though x |x|^2 = c^3 t^3 is past the doubles (c = 2^350) or below them (c = 2^-370)
    c = 2.0**p
    x = c * np.array([1.0, 2.0, 3.0])
    fit = sf.memory_polynomial_fit(x, c * np.array([3.0, 14.0, 39.0]), 3, 1)
    np.testing.assert_allclose(fit, [[1.0], [1 / c], [c**-2]], rtol=1e-13, atol=0)


def test_orders_whose_powers_would_overflow_unscaled() -> None:
    # moduli in [1.9, 1.99): |x|^1099 passes 2^1024, but |u| < 1/sqrt(2) keeps every power in
    # range, and so high an order is ill-conditioned: rejected, not overflowed
    i = np.arange(1100)
    x = (1.9 + 0.09 * (i % 7) / 7) * np.exp(0.7j * i)
    with pytest.raises(ValueError, match=r"^the samples do not determine"):
        sf.memory_polynomial_fit(x, x, 1100, 1)


@pytest.mark.parametrize("a", [1j, 1 + 1j, -1.0])
def test_a_coefficient_past_the_doubles(a: complex) -> None:
    # y = a 2^1620 x: the coefficient's nonzero parts are infinite, a zero part stays 0
    shape = np.array([1.0, 0.5j, 0.6 + 0.8j])
    fit = sf.memory_polynomial_fit(2.0**-600 * shape, a * 2.0**1020 * shape, 1, 1)
    want = complex(math.copysign(math.inf, a.real) if a.real else 0.0, math.inf if a.imag else 0)
    assert abs(fit[0, 0].real) == abs(want.real) and fit[0, 0].imag == want.imag
    assert np.sign(fit[0, 0].real) == np.sign(want.real)


def test_a_zero_output_fits_zero() -> None:
    assert sf.memory_polynomial_fit(cplx(10), np.zeros(10), 2, 2).tolist() == [[0j, 0j], [0j, 0j]]


@pytest.mark.parametrize(
    ("samples", "output", "orders", "delays", "match"),
    [
        ([1.0, 2.0], [1.0], 1, 1, "^output must have the same length"),
        ([[1.0, 2.0]], [[1.0, 2.0]], 1, 1, "^samples must be one-dimensional"),
        ([1.0, 2.0], [[1.0, 2.0]], 1, 1, "^output must be one-dimensional"),
        ([1.0, 2.0], ["a", "b"], 1, 1, "^output must be"),
        ([1.0, 2.0], [1.0, 2.0], 0, 1, "^orders and delays must be at least 1"),
        ([1.0, 2.0], [1.0, 2.0], 1, 0, "^orders and delays must be at least 1"),
        ([1.0, 2.0], [1.0, 2.0], -1, 1, "^orders must be non-negative"),
        ([1.0, 2.0], [1.0, 2.0], 1.0, 1, "^orders must be an integer"),
        ([1.0, 2.0], [1.0, 2.0], 1, True, "^delays must be an integer"),
        ([1.0, 2.0, 3.0], [1.0, 2.0, 3.0], 2, 2, r"^there must be at least orders \* delays"),
        ([], [], 1, 1, r"^there must be at least orders \* delays"),
        ([1.0, math.nan], [1.0, 2.0], 1, 1, "^samples and output must be finite"),
        ([1.0, 2.0], [1.0, complex(0, math.inf)], 1, 1, "^samples and output must be finite"),
        # x |x| spans 1e400: its x = 1 entry is below 2^-1074 of the column's largest
        ([1e200, 1.0], [1.0, 2.0], 2, 1, "^the samples do not determine"),
        ([1e200j, 1.0], [1.0, 2.0], 2, 1, "^the samples do not determine"),
        ([0.0, 0.0, 0.0], [1.0, 2.0, 3.0], 1, 1, "^the samples do not determine"),
        ([1.0, -1.0, 1.0, 1.0], [1.0, 2.0, 3.0, 4.0], 2, 1, "^the samples do not determine"),
        ([0.0, 0, 0, 0, 2], np.ones(5), 1, 2, "^the samples do not determine"),
    ],
)
def test_rejected(samples: Any, output: Any, orders: Any, delays: Any, match: str) -> None:
    with pytest.raises(ValueError, match=match):
        sf.memory_polynomial_fit(samples, output, orders, delays)


def test_a_constant_envelope_does_not_determine_the_orders() -> None:
    x = np.exp(0.7j * np.arange(30))
    with pytest.raises(ValueError, match=r"^the samples do not determine"):
        sf.memory_polynomial_fit(x, cplx(30), 2, 1)
    assert sf.memory_polynomial_fit(x, x, 1, 3).shape == (1, 3)
