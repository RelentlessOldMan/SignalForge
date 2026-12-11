"""Noise figure by the cold-source (gain) method (conventions: Noise figure, Cold source;
ADR 0792)."""

from __future__ import annotations

import math
from fractions import Fraction

import pytest

import signalforge as sf

K = 1.380649e-23  # Boltzmann's constant, exact in the SI


@pytest.mark.parametrize("te", [0.0, 35.0, 290.0, 1500.0, 12000.0])
@pytest.mark.parametrize("ts", [0.0, 77.0, 290.0, 300.0])
@pytest.mark.parametrize(("gain_db", "bw"), [(20.0, 1e6), (-3.0, 4e3), (63.5, 2.5e7)])
def test_measures_a_simulated_device(te: float, ts: float, gain_db: float, bw: float) -> None:
    # a device adding te kelvin: the output noise is k B G (source + te)
    p = K * bw * 10 ** (gain_db / 10) * (ts + te)
    if p == 0:  # a 0 K source into a noiseless device has no output power to measure
        with pytest.raises(ValueError):
            sf.noise_figure_cold_source(p, gain_db, bw, source_temperature=ts)
        return
    r = sf.noise_figure_cold_source(p, gain_db, bw, source_temperature=ts)
    assert r.noise_temperature == pytest.approx(te, abs=1e-9 * (ts + te))
    assert r.noise_factor == pytest.approx(1 + te / 290, rel=1e-11, abs=1e-12)
    assert r.noise_figure_db == math.log10(r.noise_factor) * 10


def test_the_textbook_case() -> None:
    # -174 dBm/Hz is k T0; an amplifier of 30 dB gain and 3 dB noise figure over 1 MHz puts out
    # k T0 B G F, about -81 dBm
    f = 10**0.3
    p = K * 290 * 1e6 * 1000 * f
    r = sf.noise_figure_cold_source(p, 30.0, 1e6)
    assert r.noise_figure_db == pytest.approx(3.0, abs=1e-12)
    assert r.noise_temperature == pytest.approx(290 * (f - 1), rel=1e-12, abs=0)
    assert 10 * math.log10(p / 1e-3) == pytest.approx(-80.98, abs=0.01)


def test_the_default_source_is_t0() -> None:
    a = sf.noise_figure_cold_source(1e-12, 40.0, 1e5)
    b = sf.noise_figure_cold_source(1e-12, 40.0, 1e5, source_temperature=290.0)
    assert a == b


def test_matches_the_y_factor_method() -> None:
    # the same device seen hot (ENR 15 dB) and cold: both methods give its noise figure
    te, gain_db, bw = 438.0, 25.0, 2e6
    g = K * bw * 10 ** (gain_db / 10)
    th = 290 * (1 + 10**1.5)
    y = sf.noise_figure_y_factor(g * (th + te), g * (290 + te), 15.0)
    c = sf.noise_figure_cold_source(g * (290 + te), gain_db, bw)
    assert c.noise_factor == pytest.approx(y.noise_factor, rel=1e-12, abs=0)


def test_below_one_is_returned() -> None:
    # less output than k Ts B G alone: a negative noise temperature, F between 0 and 1
    p = K * 1e6 * 100 * 145
    r = sf.noise_figure_cold_source(p, 20.0, 1e6)
    assert r.noise_temperature == pytest.approx(-145.0, rel=1e-12, abs=0)
    assert r.noise_factor == pytest.approx(0.5, rel=1e-12, abs=0)


@pytest.mark.parametrize(
    ("p", "g", "bw"),
    [
        (1.380649e-21, 3000.0, 1e-300),  # k B = 1.4e-323 is subnormal: 3 digits
        (1.380649e269, 3200.0, 1e-30),  # G = 10^320 is past the doubles, k B G = 1.4e267
        (1.380649e-51, -3300.0, 1e300),  # G = 10^-330 is below them, k B G = 1.4e-53
        (1.380649e-300, 0.0, 2.0**-1000),  # k B = 1.5e-324 rounds to the smallest subnormal
    ],
)
def test_k_b_g_outside_the_doubles(p: float, g: float, bw: float) -> None:
    # T_e = P/(k B G) - T_s in exact fractions from the arguments as given: about 100 - 290
    want = Fraction(p) / (Fraction(K) * Fraction(bw) * Fraction(10) ** int(g // 10)) - 290
    r = sf.noise_figure_cold_source(p, g, bw)
    assert r.noise_temperature == pytest.approx(float(want), rel=1e-14, abs=0)
    assert r.noise_factor == pytest.approx(float(1 + want / 290), rel=1e-14, abs=0)


def test_a_gain_past_every_double() -> None:
    # P/(k B G) = 1e-12/(1.38e-17 1e400) is 0 in doubles: a 0 K source gives T_e = 0, F = 1
    r = sf.noise_figure_cold_source(1e-12, 4000.0, 1e6, source_temperature=0.0)
    assert (r.noise_factor, r.noise_temperature) == (1.0, 0.0)
    r = sf.noise_figure_cold_source(1e-12, 1e300, 1e6, source_temperature=0.0)
    assert (r.noise_factor, r.noise_temperature) == (1.0, 0.0)


@pytest.mark.parametrize(
    ("p", "g", "bw", "ts"),
    [
        (0.0, 20.0, 1e6, 290.0),  # no output power
        (-1e-12, 20.0, 1e6, 290.0),
        (math.inf, 20.0, 1e6, 290.0),
        (math.nan, 20.0, 1e6, 290.0),
        (1e-12, math.inf, 1e6, 290.0),
        (1e-12, math.nan, 1e6, 290.0),
        (1e-12, 4000.0, 1e6, 290.0),  # P/(k B G) = 7e-396 is 0 in doubles: F = 0
        (1e-12, 20.0, 0.0, 290.0),
        (1e-12, 20.0, -1e6, 290.0),
        (1e-12, 20.0, math.inf, 290.0),
        (1e-12, 3000.0, 1e300, 290.0),  # P/(k B G) = 7e-590 is 0 in doubles: F = 0
        (1e-12, 20.0, 1e6, -1.0),
        (1e-12, 20.0, 1e6, math.nan),
        (1e-12, 20.0, 1e6, math.inf),
        (K * 1e6 * 100 * 290, 20.0, 1e6, 1000.0),  # F < 0
        (1e-12, -4000.0, 1e6, 290.0),  # P/(k B G) = 7e404 is past the doubles
        (1e-12, -4000.0, 1e6, 0.0),  # the same with a 0 K source: F is still infinite
    ],
)
def test_rejects(p: float, g: float, bw: float, ts: float) -> None:
    with pytest.raises(ValueError):
        sf.noise_figure_cold_source(p, g, bw, source_temperature=ts)
