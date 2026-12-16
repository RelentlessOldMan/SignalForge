"""The Y-factor noise figure in every bin of two spectra (conventions: Noise figure, Spectrum;
ADR 0794)."""

from __future__ import annotations

import math

import numpy as np
import pytest

import signalforge as sf

T0 = 290.0


def test_each_bin_is_the_scalar_call() -> None:
    rng = np.random.default_rng(3)
    cold = rng.uniform(0.5, 2.0, 40)
    hot = cold * rng.uniform(1.5, 30.0, 40)
    enr = rng.uniform(5.0, 25.0, 40)
    for e in (enr, 15.0):
        r = sf.noise_figure_y_factor_spectrum(hot, cold, e, cold_temperature=250.0)
        for i in range(40):
            s = sf.noise_figure_y_factor(
                hot[i], cold[i], float(np.broadcast_to(e, 40)[i]), cold_temperature=250.0
            )
            assert r.y_factor[i] == s.y_factor
            assert r.noise_factor[i] == s.noise_factor
            assert r.noise_figure_db[i] == s.noise_figure_db
            assert r.noise_temperature[i] == s.noise_temperature


def test_a_device_whose_noise_rises_with_frequency() -> None:
    # T_e from 50 K to 500 K across the band, read through an ENR table that falls 2 dB
    te = np.linspace(50.0, 500.0, 64)
    enr_db = np.linspace(15.5, 13.5, 64)
    th = T0 * (1 + 10 ** (enr_db / 10))
    gain_shape = 1e-12 * (1 + 0.5 * np.sin(np.linspace(0, 3, 64)))  # cancels in each Y
    r = sf.noise_figure_y_factor_spectrum(gain_shape * (th + te), gain_shape * (T0 + te), enr_db)
    np.testing.assert_allclose(r.noise_temperature, te, rtol=0, atol=1e-9 * 3500)
    np.testing.assert_allclose(r.noise_factor, 1 + te / T0, rtol=1e-12, atol=0)
    assert r.noise_figure_db.shape == (64,)
    assert r.noise_figure_db[0] < r.noise_figure_db[-1]


def test_one_bin() -> None:
    r = sf.noise_figure_y_factor_spectrum([10.0], [1.0], [15.0])
    assert r.noise_figure_db[0] == pytest.approx(15 - 10 * math.log10(9), rel=1e-14, abs=0)


def test_results_are_float_arrays() -> None:
    r = sf.noise_figure_y_factor_spectrum([10, 6], [1, 2], 10)
    for a in (r.y_factor, r.noise_factor, r.noise_figure_db, r.noise_temperature):
        assert isinstance(a, np.ndarray) and a.dtype == np.float64 and a.shape == (2,)
    assert r.noise_factor.tolist() == [10 / 9, 5.0]


@pytest.mark.parametrize(
    ("hot", "cold", "enr", "match"),
    [
        ([], [], 15.0, "hot_psd"),
        ([2.0, 3.0], [1.0], 15.0, "same"),
        ([2.0], [1.0, 1.0], 15.0, "same"),
        ([[2.0]], [[1.0]], 15.0, "hot_psd"),
        ([2.0, 3.0], [1.0, 1.0], [15.0, 15.0, 15.0], "enr_db"),
        ([2.0, 3.0], [1.0, 1.0], [[15.0, 15.0]], "enr_db"),
        ([2.0, 1.0], [1.0, 1.0], 15.0, "bin 1"),  # Y = 1
        ([2.0, 3.0], [1.0, 0.0], 15.0, "bin 1"),
        ([2.0, math.nan], [1.0, 1.0], 15.0, "bin 1"),
        ([2.0, 3.0], [1.0, 1.0], [15.0, math.inf], "bin 1"),
        ([2.0, 3.0], [1.0, 1.0], [4000.0, 15.0], "bin 0"),
    ],
)
def test_rejects(hot: object, cold: object, enr: object, match: str) -> None:
    with pytest.raises(ValueError, match=match):
        sf.noise_figure_y_factor_spectrum(hot, cold, enr)  # type: ignore[arg-type]


def test_rejects_a_bin_with_no_positive_noise_factor() -> None:
    with pytest.raises(ValueError, match="bin 2"):
        sf.noise_figure_y_factor_spectrum(
            [3.0, 3.0, 2.0], [1.0, 1.0, 1.0], [15.0, 15.0, 0.0], cold_temperature=580.0
        )


def test_returns_a_bin_below_one() -> None:
    # ENR 1 (0 dB), Y = 12: F = 1/11
    r = sf.noise_figure_y_factor_spectrum([12.0, 3.0], [1.0, 1.0], [0.0, 15.0])
    assert r.noise_factor[0] == pytest.approx(1 / 11, rel=1e-14, abs=0)


@pytest.mark.parametrize("tc", [0.0, -1.0, math.nan])
def test_rejects_the_cold_temperature(tc: float) -> None:
    with pytest.raises(ValueError, match=r"^cold_temperature"):
        sf.noise_figure_y_factor_spectrum([2.0], [1.0], 15.0, cold_temperature=tc)


@pytest.mark.parametrize(
    ("hot", "cold", "enr", "match"),
    [
        ([2.0, math.nan], [1.0, 0.0], 15.0, "^bin 1: cold_psd must be positive$"),
        ([2.0, 1.0], [1.0, 1.0], 15.0, "^bin 1: hot_psd must be greater than cold_psd$"),
        ([2.0, 3.0], [1.0, 1.0], [4000.0, 15.0], "^bin 0: enr_db is too large$"),
        ([2.0, 3.0], [1.0, 1.0], [15.0, 0.0], "^bin 1: the hot and cold powers give no finite"),
    ],
)
def test_a_bin_error_names_the_spectra(hot: object, cold: object, enr: object, match: str) -> None:
    with pytest.raises(ValueError, match=match):
        sf.noise_figure_y_factor_spectrum(hot, cold, enr, cold_temperature=580.0)  # type: ignore[arg-type]


@pytest.mark.parametrize(("tc", "per_bin"), [(290.0, True), (77.0, True), (290.0, False)])
def test_every_bin_is_the_scalar_call_bit_for_bit(tc: float, per_bin: bool) -> None:
    rng = np.random.default_rng(7)
    n = 2000
    cold = 10.0 ** rng.uniform(-300, 300, n)
    hot = cold * (1 + 10.0 ** rng.uniform(-6, 3, n))
    enr = rng.uniform(-5, 40, n) if per_bin else np.full(n, 21.5)
    r = sf.noise_figure_y_factor_spectrum(hot, cold, enr if per_bin else 21.5, cold_temperature=tc)
    for i in range(n):
        s = sf.noise_figure_y_factor(hot[i], cold[i], enr[i], cold_temperature=tc)
        got = (r.y_factor[i], r.noise_factor[i], r.noise_figure_db[i], r.noise_temperature[i])
        assert got == (s.y_factor, s.noise_factor, s.noise_figure_db, s.noise_temperature)


@pytest.mark.parametrize(
    ("hot", "cold", "enr", "tc", "match"),
    [
        # Y = -1, T_c = 29 K, ENR 1/2: F = (1/2 - 0.9)/(-2) = 0.2 > 0, but cold is negative
        ([2.0, 1.0], [1.0, -1.0], -10 * math.log10(2), 29.0, "^bin 1: cold_psd must be positive"),
        # Y = 1/2, T_c = 2900 K, ENR 1: F = (1 - 4.5)/(-1/2) = 7 > 0, but hot is below cold
        ([20.0, 0.5], [1.0, 1.0], [25.0, 0.0], 2900.0, "^bin 1: hot_psd must be greater"),
    ],
)
def test_a_positive_f_from_bad_powers_is_rejected(
    hot: list[float], cold: list[float], enr: object, tc: float, match: str
) -> None:
    with pytest.raises(ValueError, match=match):
        sf.noise_figure_y_factor_spectrum(hot, cold, enr, cold_temperature=tc)  # type: ignore[arg-type]


def test_rejects_an_enr_of_minus_infinity() -> None:
    # ADR 0890: ENR = 0 at -inf dB, and with a cold source below 290 K, F came out finite
    with pytest.raises(ValueError, match="bin 1: enr_db"):
        sf.noise_figure_y_factor_spectrum(
            [2.0, 3.0], [1.0, 1.0], [15.0, -math.inf], cold_temperature=77
        )
