"""Middleton Class A noise (conventions: Channel, Impulsive noise; ADR 0934)."""

from __future__ import annotations

import math
from decimal import Decimal, localcontext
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


def test_variance_divides_before_scaling() -> None:
    # P G overflows but P (G/(1 + G)) does not: z scaled by 2^506 and P by 2^1012 scale the
    # density by 2^-1012, every term a normal double (ADR 0941)
    big = 2.0**1012
    z = np.array([0, 0.3, 1j, 0.8 - 0.6j, 1.2])
    want = sf.class_a_pdf(z, 1.0, 1.0, 1e5) * 2.0**-1012
    np.testing.assert_allclose(sf.class_a_pdf(z * 2.0**506, big, 1.0, 1e5), want, rtol=1e-15)
    y = sf.class_a_noise(np.zeros(4000), big, 1.0, 1e5, seed=3)
    assert np.all(np.isfinite(y))
    assert 0.9 < np.mean(np.abs(y * 2.0**-506) ** 2) < 1.1


def test_subnormal_variance_density() -> None:
    # G = 1e-320 makes s_0 subnormal and w_0/(pi s_0) infinite; at r^2 >= 1 its term is 0 and
    # s_m = m otherwise, so the density is the sum of the Rayleigh terms
    z = np.array([1, 1j, 3])
    want = [
        sum(
            math.exp(-1) / math.factorial(m) / (math.pi * m) * math.exp(-r2 / m)
            for m in range(1, 30)
        )
        for r2 in np.abs(z) ** 2
    ]
    np.testing.assert_allclose(sf.class_a_pdf(z, 1.0, 1.0, 1e-320), want, rtol=1e-13)
    # s_0 = 1e-310 at r^2/s_0 = 20.25: the term is finite though its factor is not
    with localcontext() as ctx:
        ctx.prec = 40
        s0f = 1e-310  # the double itself, as the code sees it
        r2, s0 = Decimal(4.5e-155 * 4.5e-155), Decimal(s0f)
        peak = float(Decimal(math.exp(-1)) / (Decimal(math.pi) * s0) * (-(r2 / s0)).exp())
    assert 1e300 < peak < 1e301
    np.testing.assert_allclose(sf.class_a_pdf([4.5e-155], 1.0, 1.0, 1e-310), [peak], rtol=1e-12)


def test_term_under_the_normal_doubles() -> None:
    # P = 1, A = 1e-30, G = 1e-300: s_0 = 1e-300 and w_0/(pi s_0) is finite, but at r^2/s_0 = 740
    # e^(-r^2/s_0) is subnormal and the product kept 3 digits; the term in logs keeps them (ADR
    # 0950); both terms in 40-digit decimal arithmetic
    z = math.sqrt(740e-300)
    with localcontext() as ctx:
        ctx.prec = 40
        r2 = Decimal(z * z)
        ts = ((math.exp(-1e-30), 1e-300), (1e-30 * math.exp(-1e-30), 1e30))
        want = float(
            sum(
                Decimal(w) / (Decimal(math.pi) * Decimal(s)) * (-(r2 / Decimal(s))).exp()
                for w, s in ts
            )
        )
    np.testing.assert_allclose(sf.class_a_pdf([z], 1.0, 1e-30, 1e-300), [want], rtol=1e-12)


def test_square_past_the_doubles() -> None:
    # P = 1e308, A = 1, G = 1e10: |z|^2 = 1.96e308 is past the doubles though |z|^2/s_m is not; the
    # density is subnormal, not 0 (ADR 0951); all 22 terms in 40-digit decimal arithmetic
    p, a, g = 1e308, 1.0, 1e10
    ts, w = [], math.exp(-a)
    for m in range(22):
        ts.append((w, p * ((m / a + g) / (1 + g))))
        w = w * a / (m + 1)
    vals = [1.4e154, 1.4e154j, 1e154 - 1e154j]
    with localcontext() as ctx:
        ctx.prec = 40
        pi = Decimal(math.pi)
        want = [
            float(sum(Decimal(w) / (pi * Decimal(s)) * (-(r2 / Decimal(s))).exp() for w, s in ts))
            for r2 in (Decimal(v.real) ** 2 + Decimal(v.imag) ** 2 for v in map(complex, vals))
        ]
    assert 1e-310 < want[0] < 1e-309
    np.testing.assert_allclose(sf.class_a_pdf(vals, p, a, g), want, rtol=1e-12)


@pytest.mark.parametrize(
    ("p", "a", "g", "vals"),
    [
        (1e-300, 30.0, 1e-20, [0, 1.3e-160, 1.3e-160j]),
        (1e-307, 50.0, 1e-14, [0, 1e-170, 2e-161]),
        (1.0, 1.0, 1e-320, [5.5e-160, 5.8e-160j]),
        (3.0, 1.0, 9.995e-321, [1e-159]),
        (0.25, 1.0, 4e-310, [2.2e-155]),
        (1e-300, 1.0, 1e-20, [1.2e-148]),
        (0.4, 1.0, 1e-320, [1.697e-159]),
        (0.3, 1.0, 1e-320, [1.47e-159j]),
    ],
)
def test_variance_under_the_normal_doubles(
    p: float, a: float, g: float, vals: list[complex]
) -> None:
    # s_0 = P (G/(1 + G)) is subnormal: s_m, pi s_m and |z|^2 rounded there cost up to 2.7e-4;
    # taken at P 2^-2h, z 2^-h, and a subnormal |z|^2 at 2^-2k, the density is right to the
    # doubles (ADR 0953); at P >= 1/2 (h = 0 or more) s_m is the convention's double; the reference
    # is the sum with s_m = P times the ratio (that double at P >= 1/2) and |z|^2 exact, in 40-digit
    # decimals; the term in logs keeps about 1e-13 (ln s_0 = -736). P = 0.25 takes the term in logs
    # with h = -1, and P = 1e-300 at z = 1.2e-148 a last term that at P 2^-2h is under the normal
    # doubles though its exponential is not; P = 0.4 and 0.3 a ratio so small that s_0 at P 2^-2h
    # is still subnormal, taken at 2^600 (ADR 0954); a term in logs keeps (|ln s_m| + t) 2^-53,
    # 1.6e-13 at t = 720
    ts, w = [], math.exp(-a)
    m = 0
    while True:
        ts.append((w, (m / a + g) / (1 + g)))
        if m > a and w < 1e-20:
            break
        m += 1
        w = w * a / m
    with localcontext() as ctx:
        ctx.prec = 40
        pi = Decimal("3.141592653589793238462643383279502884197")
        want = []
        for v in map(complex, vals):
            r2 = Decimal(v.real) ** 2 + Decimal(v.imag) ** 2
            ss = [Decimal(p) * Decimal(q) if p < 0.5 else Decimal(p * q) for _, q in ts]
            want.append(
                float(
                    sum(
                        Decimal(w) / (pi * s) * (-(r2 / s)).exp()
                        for (w, _), s in zip(ts, ss, strict=True)
                    )
                )
            )
    np.testing.assert_allclose(sf.class_a_pdf(vals, p, a, g), want, rtol=3e-13)


def test_far_out_at_small_power_is_zero() -> None:
    # P = 1e-300 takes z at 2^-h, h = -498 (ADR 0953): z = 1e300 or 1.7e308 goes past the doubles
    # there, quietly; |z|^2/s_m is past them too, so the density is 0 (and NumPy does not warn)
    np.testing.assert_array_equal(
        sf.class_a_pdf([1e300, 1.7e308j, -1.7e308], 1e-300, 1.0, 1e-20), [0.0, 0.0, 0.0]
    )


def test_past_the_doubles_raises() -> None:
    # a variance past the doubles, one that underflows to 0, and a density past the doubles
    for p, a, g in [(1e308, 1e-3, 1e-3), (1e-300, 1.0, 1e-300)]:
        with pytest.raises(ValueError, match="variance"):
            sf.class_a_pdf([1], p, a, g)
        with pytest.raises(ValueError, match="variance"):
            sf.class_a_noise([1], p, a, g, seed=1)
    with pytest.raises(ValueError, match="density"):
        sf.class_a_pdf([1, 0], 1.0, 1.0, 1e-320)
