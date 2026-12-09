"""Two-tone seventh-order intermodulation and IP7 (conventions: Two-tone intermodulation;
ADR 0791)."""

from __future__ import annotations

import math

import numpy as np
import pytest

import signalforge as sf

N = 4096


def two_tones(a: float, k1: int, k2: int) -> np.ndarray:
    n = np.arange(N)
    return a * (np.cos(2 * np.pi * k1 * n / N) + np.cos(2 * np.pi * k2 * n / N))


@pytest.mark.parametrize("a", [0.3, 0.6])
@pytest.mark.parametrize("a7", [0.01, -0.5, 3.0])
def test_the_intercept_matches_the_expansion(a7: float, a: float) -> None:
    # y = x + a7 x^7 on equal tones: products (35/64) a7 A^7, tones A(1 + (1225/64) a7 A^6)
    x = two_tones(a, 400, 433)
    r = sf.two_tone_ip7(x + a7 * x**7, N, 400, 433)
    pt = (a * (1 + 1225 / 64 * a7 * a**6)) ** 2 / 2
    p7 = (35 / 64 * a7 * a**7) ** 2 / 2
    assert r.ip7_db == pytest.approx((70 * math.log10(pt) - 10 * math.log10(p7)) / 6, abs=1e-7)
    assert r.imd_dbc[0] == pytest.approx(r.imd_dbc[1], abs=1e-6)
    np.testing.assert_allclose(r.imd_frequencies, [301, 532])
    assert r.worst_imd_dbc == max(r.imd_dbc)


def test_small_drive_tends_to_the_textbook_intercept() -> None:
    # A_IP7^6 = 64/(35|a7|); the tones' growth moves it by about 0.02 dB at this drive
    x = two_tones(0.3, 400, 433)
    r = sf.two_tone_ip7(x + 0.2 * x**7, N, 400, 433)
    assert r.ip7_db == pytest.approx(10 * math.log10((64 / (35 * 0.2)) ** (1 / 3) / 2), abs=0.03)


def test_a_quintic_has_no_seventh_order_products() -> None:
    x = two_tones(0.5, 400, 433)
    r = sf.two_tone_ip7(x + 0.1 * x**3 + 0.1 * x**5, N, 400, 433)
    assert r.worst_imd_dbc < -200  # rounding only: a quintic makes no 4f1 - 3f2 line


def test_complex_envelope_septic() -> None:
    # y = x + a7 |x|^6 x on A(e^{jw1 n} + e^{jw2 n}): products a7 A^7, tones A(1 + 35 a7 A^6)
    a, a7 = 0.4, 0.2
    n = np.arange(N)
    x = a * (np.exp(2j * np.pi * -300 * n / N) + np.exp(2j * np.pi * 200 * n / N))
    r = sf.two_tone_ip7(x + a7 * np.abs(x) ** 6 * x, N, -300, 200)
    pt = (a * (1 + 35 * a7 * a**6)) ** 2
    p7 = (a7 * a**7) ** 2
    np.testing.assert_allclose(r.imd_frequencies, [-1800, 1700])
    assert r.ip7_db == pytest.approx((70 * math.log10(pt) - 10 * math.log10(p7)) / 6, abs=1e-9)


def test_a_linear_input_has_an_infinite_intercept() -> None:
    r = sf.two_tone_ip7(two_tones(1.0, 400, 433), N, 400, 433)
    assert r.ip7_db > 1e300 or math.isinf(r.ip7_db)


@pytest.mark.parametrize(
    ("k1", "k2"),
    [
        (30, 40),  # 4f1 - 3f2 = 0, the DC group
        (50, 30),  # f1 not below f2
    ],
)
def test_rejects(k1: int, k2: int) -> None:
    x = two_tones(1.0, 30, 50) if k2 != 40 else two_tones(1.0, 30, 40)
    with pytest.raises(ValueError):
        sf.two_tone_ip7(x, N, k1, k2)


def test_the_lower_orders_are_unchanged_by_the_shared_code() -> None:
    x = two_tones(1e-3, 400, 433)
    assert sf.two_tone_imd(x - 0.3 * x**3, N, 400, 433).ip3_db == pytest.approx(
        10 * math.log10(4 / (3 * 0.3) / 2), abs=2e-4
    )
    assert sf.two_tone_ip5(two_tones(0.1, 400, 433) * 1, N, 400, 433).worst_imd_dbc < -200
