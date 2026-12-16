"""Ambiguity function (conventions: Ambiguity function; ADR 0916)."""

import numpy as np
import pytest

import signalforge as sf


def test_zero_doppler_is_the_autocorrelation() -> None:
    rng = np.random.default_rng(1)
    x = rng.standard_normal(20) + 1j * rng.standard_normal(20)
    a = sf.ambiguity_function(x, [0.0])
    assert a.shape == (1, 39)
    assert a.dtype == np.complex128
    np.testing.assert_allclose(a[0], sf.cross_correlation(x, x), rtol=0, atol=1e-12)


def test_rows_are_shifted_cross_correlations() -> None:
    rng = np.random.default_rng(2)
    x = rng.standard_normal(15)
    f = np.array([0.1, -0.23, 0.5])
    a = sf.ambiguity_function(x, f)
    n = np.arange(15)
    for row, fd in zip(a, f, strict=True):
        want = sf.cross_correlation(x * np.exp(2j * np.pi * fd * n), x)
        np.testing.assert_allclose(row, want, rtol=0, atol=1e-12)


def test_rectangle_dirichlet() -> None:
    n = 16
    f = np.array([0.03, 0.2, 1 / 16])
    a = sf.ambiguity_function(np.ones(n), f)
    want = np.abs(np.sin(np.pi * f * n) / np.sin(np.pi * f))
    np.testing.assert_allclose(np.abs(a[:, n - 1]), want, rtol=0, atol=1e-12)
    # a null at the first Doppler of 1/N
    assert abs(a[2, n - 1]) < 1e-12


def test_peak_and_symmetry() -> None:
    rng = np.random.default_rng(3)
    x = rng.standard_normal(12) + 1j * rng.standard_normal(12)
    f = np.linspace(-0.5, 0.5, 21)
    a = np.abs(sf.ambiguity_function(x, f))
    energy = np.sum(np.abs(x) ** 2)
    assert a.max() == pytest.approx(energy, rel=1e-12, abs=0)
    assert a[10, 11] == pytest.approx(energy, rel=1e-12, abs=0)
    # |A(-k, -f)| = |A(k, f)|
    np.testing.assert_allclose(a, a[::-1, ::-1], rtol=0, atol=1e-12)


def test_doppler_is_periodic() -> None:
    x = np.array([1.0, -2.0, 0.5, 3.0])
    a = sf.ambiguity_function(x, [0.3, 1.3, -0.7])
    np.testing.assert_allclose(a[0], a[1], rtol=0, atol=1e-12)
    np.testing.assert_allclose(a[0], a[2], rtol=0, atol=1e-12)


def test_huge_doppler_keeps_its_phase() -> None:
    # 2^40 + 0.25 is exact, and so is its product with each n; only the reduction to turns keeps
    # the angle exact
    x = np.arange(1.0, 16.0)
    a = sf.ambiguity_function(x, [0.25, 2.0**40 + 0.25])
    np.testing.assert_allclose(a[1], a[0], rtol=0, atol=1e-12)


def test_barker_zero_doppler() -> None:
    a = sf.ambiguity_function(sf.barker_code(13), [0.0])[0]
    assert a[12] == 13
    assert np.max(np.abs(np.delete(a, 12))) == pytest.approx(1)


@pytest.mark.parametrize(
    ("samples", "frequencies", "what"),
    [
        ([], [0.0], "samples"),
        ([[1.0]], [0.0], "samples"),
        ([1.0, np.nan], [0.0], "samples"),
        ([1.0, 1j * np.inf], [0.0], "samples"),
        ([1.0], [], "frequencies"),
        ([1.0], [[0.0]], "frequencies"),
        ([1.0], [np.inf], "frequencies"),
        ([1.0], [0.1j], "frequencies"),
        ([], [], "samples"),
    ],
)
def test_bad_arguments(samples: object, frequencies: object, what: str) -> None:
    with pytest.raises(ValueError, match=rf"^{what}"):
        sf.ambiguity_function(samples, frequencies)  # type: ignore[arg-type]
