"""Middleton Class A noise (conventions: Channel, Impulsive noise; ADR 0934)."""

from __future__ import annotations

import math
from typing import Any

import numpy as np
import pytest

import signalforge as sf


def test_large_gaussian_ratio_is_gaussian() -> None:
    # every variance is P (m/A + G)/(1 + G), within 1e-12 of P while the weights hold
    z = np.array([0, 0.3, 1j, 1 - 1j, 2.5])
    want = np.exp(-(np.abs(z) ** 2) / 2.0) / (2.0 * math.pi)
    np.testing.assert_allclose(sf.class_a_pdf(z, 2.0, 1e-3, 1e12), want, rtol=1e-9)


def test_small_index_is_the_background() -> None:
    # A = 1e-9: the m = 0 term, variance P G/(1 + G), holds all but 1e-9 of the weight
    z = np.array([0, 0.01, 0.05j])
    s0 = 1.0 * 0.01 / 1.01
    want = np.exp(-(np.abs(z) ** 2) / s0) / (math.pi * s0)
    np.testing.assert_allclose(sf.class_a_pdf(z, 1.0, 1e-9, 0.01), want, rtol=2e-9)


def test_real_values_are_complex_with_zero_imaginary_part() -> None:
    x = np.array([0.0, 0.4, -1.5])
    np.testing.assert_array_equal(
        sf.class_a_pdf(x, 1.0, 0.2, 0.05), sf.class_a_pdf(x + 0j, 1.0, 0.2, 0.05)
    )


def test_noise_power_and_tail() -> None:
    # P(|n|^2 > t) = sum_m w_m e^(-t/s_m); 2 * 10^5 draws leave a standard error under 0.002
    power, a, g = 1.5, 0.1, 0.01
    n = sf.class_a_noise(np.zeros(200_000), power, a, g, seed=3)
    assert abs(np.mean(np.abs(n) ** 2) / power - 1) < 0.05
    w, s, m = [], [], 0
    wm = math.exp(-a)
    while True:
        w.append(wm)
        s.append(power * (m / a + g) / (1 + g))
        if m > a and wm < 1e-20:
            break
        m += 1
        wm *= a / m
    for t in (0.01, 0.1, 1.0, 5.0, 20.0):
        want = sum(wi * math.exp(-t / si) for wi, si in zip(w, s, strict=True))
        assert abs(np.mean(np.abs(n) ** 2 > t) - want) < 0.005, t


def test_noise_is_added() -> None:
    x = np.exp(0.2j * np.arange(50))
    np.testing.assert_allclose(
        sf.class_a_noise(x, 1.0, 0.3, 0.1, seed=8) - x,
        sf.class_a_noise(np.zeros(50), 1.0, 0.3, 0.1, seed=8),
        rtol=0,
        atol=1e-12,
    )


def test_seeded_runs_repeat() -> None:
    np.testing.assert_array_equal(
        sf.class_a_noise(np.ones(40), 1.0, 0.5, 0.1, seed=6),
        sf.class_a_noise(np.ones(40), 1.0, 0.5, 0.1, seed=6),
    )


@pytest.mark.parametrize(
    ("kw", "match"),
    [
        ({"noise_power": 0.0}, "noise_power"),
        ({"noise_power": math.inf}, "noise_power"),
        ({"impulsive_index": 0.0}, "impulsive_index"),
        ({"impulsive_index": 100.5}, "impulsive_index"),
        ({"impulsive_index": math.nan}, "impulsive_index"),
        ({"gaussian_ratio": 0.0}, "gaussian_ratio"),
        ({"gaussian_ratio": math.inf}, "gaussian_ratio"),
    ],
)
def test_rejects(kw: dict[str, Any], match: str) -> None:
    args: dict[str, Any] = {"noise_power": 1.0, "impulsive_index": 0.1, "gaussian_ratio": 0.01}
    with pytest.raises(ValueError, match=match):
        sf.class_a_pdf([1, 1j], **{**args, **kw})
    with pytest.raises(ValueError, match=match):
        sf.class_a_noise([1, 1j], **{**args, **kw}, seed=1)


def test_rejects_values_and_seed() -> None:
    with pytest.raises(ValueError, match="values"):
        sf.class_a_pdf([1, math.nan], 1.0, 0.1, 0.01)
    with pytest.raises(ValueError, match="values"):
        sf.class_a_pdf([1, complex(1, math.nan)], 1.0, 0.1, 0.01)
    with pytest.raises(ValueError, match="values"):
        sf.class_a_pdf([[1]], 1.0, 0.1, 0.01)
    with pytest.raises(ValueError, match="samples"):
        sf.class_a_noise([[1]], 1.0, 0.1, 0.01, seed=1)
    with pytest.raises(ValueError, match="seed"):
        sf.class_a_noise([1], 1.0, 0.1, 0.01, seed=-1)
