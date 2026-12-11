"""Second-stage correction of the Y-factor noise figure (conventions: Noise figure, Second-stage
correction; ADR 0793)."""

from __future__ import annotations

import math

import pytest

import signalforge as sf

K = 1.380649e-23
T0 = 290.0


def _measure(
    t1: float, g1: float, t2: float, enr_db: float, tc: float = T0, kbg2: float = K * 1e6 * 1e4
) -> tuple[float, float, float, float]:
    # the receiver puts out kbg2 (T_in + t2); the device in front makes T_in = g1 (T_source + t1)
    th = T0 * (1 + 10 ** (enr_db / 10))
    return (
        kbg2 * (g1 * (th + t1) + t2),
        kbg2 * (g1 * (tc + t1) + t2),
        kbg2 * (th + t2),
        kbg2 * (tc + t2),
    )


@pytest.mark.parametrize("t1", [0.0, 35.0, 290.0, 1500.0])
@pytest.mark.parametrize("g1_db", [0.0, 10.0, 25.0])
@pytest.mark.parametrize("t2", [100.0, 1000.0, 8000.0])
@pytest.mark.parametrize(("enr_db", "tc"), [(15.0, 290.0), (5.0, 77.0), (25.0, 300.0)])
def test_measures_a_simulated_chain(
    t1: float, g1_db: float, t2: float, enr_db: float, tc: float
) -> None:
    g1 = 10 ** (g1_db / 10)
    r = sf.noise_figure_y_factor_corrected(*_measure(t1, g1, t2, enr_db, tc), enr_db,
                                           cold_temperature=tc)  # fmt: skip
    assert r.noise_temperature == pytest.approx(t1, rel=0, abs=1e-8 * (t1 + t2 + 300))
    assert r.noise_factor == pytest.approx(1 + t1 / T0, rel=0, abs=1e-8 * (1 + (t1 + t2) / T0))
    assert r.gain_db == pytest.approx(g1_db, rel=0, abs=1e-12)
    assert r.receiver_noise_factor == pytest.approx(1 + t2 / T0, rel=1e-11, abs=0)
    # Friis: the chain's noise factor is F1 + (F2 - 1)/G1
    assert r.system_noise_factor == pytest.approx(1 + t1 / T0 + t2 / T0 / g1, rel=1e-11, abs=0)
    assert r.noise_figure_db == 10 * math.log10(r.noise_factor)


def test_parts_are_the_y_factor_measurements() -> None:
    h, c, rh, rc = 7.0, 1.5, 3.0, 0.4
    r = sf.noise_figure_y_factor_corrected(h, c, rh, rc, 14.0, cold_temperature=250.0)
    s = sf.noise_figure_y_factor(h, c, 14.0, cold_temperature=250.0)
    q = sf.noise_figure_y_factor(rh, rc, 14.0, cold_temperature=250.0)
    assert r.system_noise_factor == s.noise_factor
    assert r.receiver_noise_factor == q.noise_factor
    g = (h - c) / (rh - rc)
    assert r.gain_db == 10 * math.log10(g)
    assert r.noise_temperature == pytest.approx(
        s.noise_temperature - q.noise_temperature / g, rel=1e-15, abs=0
    )


def test_the_correction_matters_at_low_gain() -> None:
    # a 3 dB amplifier with 100 K in front of a 2000 K receiver: uncorrected 5.5 dB too high
    r = sf.noise_figure_y_factor_corrected(*_measure(100.0, 2.0, 2000.0, 15.0), 15.0)
    assert r.noise_temperature == pytest.approx(100.0, rel=1e-9, abs=0)
    assert 10 * math.log10(r.system_noise_factor) - r.noise_figure_db == pytest.approx(
        5.52, rel=0, abs=0.01
    )


def test_below_one_is_returned() -> None:
    # the chain shows less noise than the receiver's calibration explains: T1 < 0
    r = sf.noise_figure_y_factor_corrected(*_measure(-100.0, 10.0, 500.0, 15.0), 15.0)
    assert r.noise_temperature == pytest.approx(-100.0, rel=1e-9, abs=0)
    assert 0 < r.noise_factor < 1


GOOD = (7.0, 1.5, 3.0, 0.4, 14.0, 290.0)


@pytest.mark.parametrize(
    ("i", "bad", "name"),
    [
        (0, 1.5, "hot_power"),
        (1, 0.0, "cold_power"),
        (0, math.inf, "hot_power"),
        (1, math.nan, "cold_power"),
        (2, 0.4, "receiver_hot_power"),
        (2, math.nan, "receiver_hot_power"),
        (3, 0.0, "receiver_cold_power"),
        (3, -1.0, "receiver_cold_power"),
        (4, math.inf, "enr_db"),
        (4, 4000.0, "enr_db"),
        (5, 0.0, "cold_temperature"),
        (5, math.nan, "cold_temperature"),
    ],
)
def test_rejects_arguments(i: int, bad: float, name: str) -> None:
    a = list(GOOD)
    a[i] = bad
    with pytest.raises(ValueError, match=name):
        sf.noise_figure_y_factor_corrected(*a[:5], cold_temperature=a[5])


@pytest.mark.parametrize(
    "args",
    [
        (2.0, 1.0, 3.0, 1.0, 0.0, 580.0),  # the system's F = -1
        (3.0, 1.0, 20.0, 1.0, 10.0, 580.0),  # F12 = (10 - 3)/2, the receiver's F = -10/19
        (1e300, 1e-300, 2e-300, 1e-300, 15.0, 290.0),  # Y12 overflows
        (1e300, 1e299, 2e-300, 1e-300, 15.0, 290.0),  # Y12 = 10, Y2 = 2, G1 = 9e599 overflows
        (1.5, 0.5, 2.0, 1.0, 10.0, 290.0),  # F12 = 5, F2 = 10, G1 = 1: F1 = 5 - 9 = -4
        (48.0, 8.0, 96.0, 16.0, 10.0, 290.0),  # F12 = 2, F2 = 2, G1 = 1/2: F1 = 2 - 2 = 0
    ],
)
def test_rejects_measurements(args: tuple[float, ...]) -> None:
    with pytest.raises(ValueError):
        sf.noise_figure_y_factor_corrected(*args[:5], cold_temperature=args[5])


@pytest.mark.parametrize(
    ("args", "match"),
    [
        ((2.0, 1.0, 3.0, 1.0, 0.0, 580.0), "^the hot and cold powers give"),
        ((3.0, 1.0, 20.0, 1.0, 10.0, 580.0), "^the receiver's hot and cold powers give"),
        ((3.0, 1.0, math.nan, 0.0, 10.0, 290.0), "^receiver_cold_power must be positive"),
        ((1e300, 1e299, 2e-300, 1e-300, 15.0, 290.0), "^the device's gain"),
        ((1.5, 0.5, 2.0, 1.0, 10.0, 290.0), "^the measurements give no finite positive"),
    ],
)
def test_names_the_failing_pair(args: tuple[float, ...], match: str) -> None:
    with pytest.raises(ValueError, match=match):
        sf.noise_figure_y_factor_corrected(*args[:5], cold_temperature=args[5])
