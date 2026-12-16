"""Zadoff-Chu sequences (conventions: Zadoff-Chu sequences; ADR 0905)."""

import math

import numpy as np
import pytest

import signalforge as sf


def test_by_hand() -> None:
    w = complex(math.cos(math.pi / 4), -math.sin(math.pi / 4))
    np.testing.assert_allclose(sf.zadoff_chu(1, 2), [1, -1j], rtol=0, atol=1e-15)
    np.testing.assert_allclose(sf.zadoff_chu(1, 4), [1, w, -1, w], rtol=0, atol=1e-15)
    np.testing.assert_allclose(sf.zadoff_chu(3, 4, q=1), [1, w, 1, w**5], rtol=0, atol=1e-15)
    x = sf.zadoff_chu(1, 3)
    assert x.dtype == np.complex128
    np.testing.assert_allclose(x, [1, np.exp(-2j * math.pi / 3), 1], rtol=0, atol=1e-15)


@pytest.mark.parametrize(("u", "n"), [(1, 2), (3, 8), (25, 63), (7, 12), (129, 839), (5, 16)])
def test_cazac(u: int, n: int) -> None:
    # constant amplitude and zero cyclic autocorrelation at every nonzero lag (Chu, 1972)
    x = sf.zadoff_chu(u, n)
    np.testing.assert_allclose(np.abs(x), 1.0, rtol=0, atol=1e-14)
    r = np.fft.ifft(np.abs(np.fft.fft(x)) ** 2)
    np.testing.assert_allclose(r[1:], 0.0, rtol=0, atol=1e-10)


def test_cross_correlation_of_prime_length() -> None:
    # for prime N and roots whose difference is coprime to N, every cyclic cross-correlation
    # has magnitude sqrt(N)
    a, b = sf.zadoff_chu(25, 61), sf.zadoff_chu(29, 61)
    r = np.fft.ifft(np.fft.fft(a) * np.conj(np.fft.fft(b)))
    np.testing.assert_allclose(np.abs(r), math.sqrt(61), rtol=1e-12, atol=0)


@pytest.mark.parametrize(("u", "n", "q"), [(2, 9, 3), (4, 13, -5), (1, 7, 100)])
def test_q_is_a_cyclic_shift_for_odd_length(u: int, n: int, q: int) -> None:
    # n (n + 1 + 2q) = (n + q)(n + q + 1) - q (q + 1),
    # so x_q[n] = x[n + q] exp(j pi u q (q + 1) / N)
    x, y = sf.zadoff_chu(u, n), sf.zadoff_chu(u, n, q=q)
    want = np.roll(x, -q) * np.exp(1j * math.pi * u * q * (q + 1) / n)
    np.testing.assert_allclose(y, want, rtol=0, atol=1e-12)


def test_q_by_its_residue() -> None:
    # q enters as 2q mod 2N, so q and q + N give the same sequence, bit for bit
    assert sf.zadoff_chu(5, 12, q=-7).tolist() == sf.zadoff_chu(5, 12, q=5).tolist()
    assert (
        sf.zadoff_chu(2, 9, q=10**30 + 1).tolist()
        == sf.zadoff_chu(2, 9, q=(10**30 + 1) % 9).tolist()
    )


def test_lte_pss() -> None:
    # 3GPP TS 36.211 6.11.1.1, written as there: the length-63 sequence less element 31
    for u in (25, 29, 34):
        n = np.arange(62)
        k = np.where(n < 31, u * n * (n + 1), u * (n + 1) * (n + 2))
        d = np.exp(-1j * math.pi * (k % 126) / 63)  # reduced, exactly, so the angle is accurate
        x = sf.zadoff_chu(u, 63)
        np.testing.assert_allclose(np.delete(x, 31), d, rtol=0, atol=1e-12)


@pytest.mark.parametrize(
    ("root", "length", "what"),
    [
        (1, 1, "length"),
        (1, 0, "length"),
        (1, -3, "length"),
        (1, 2**30 + 1, "length"),
        (0, 5, "root"),
        (-1, 5, "root"),
        (5, 5, "root"),
        (2, 4, "root"),
        (3, 9, "root"),
        (0, 1, "length"),
        (1.0, 5, "root"),
        (1, 5.0, "length"),
        (True, 5, "root"),
    ],
)
def test_bad_arguments(root: int, length: int, what: str) -> None:
    with pytest.raises(ValueError, match=f"^{what}"):
        sf.zadoff_chu(root, length)


@pytest.mark.parametrize("q", [1.0, True, "1", None])
def test_bad_q(q: object) -> None:
    with pytest.raises(ValueError, match=r"^q"):
        sf.zadoff_chu(1, 5, q=q)  # type: ignore[arg-type]
