"""FM pre-emphasis and de-emphasis (conventions: Analog modulation; ADR 0927)."""

import math

import numpy as np
import pytest

import signalforge as sf

FS = 48000.0


def _message(n: int) -> np.ndarray:
    k = np.arange(n)
    return np.sin(2 * np.pi * 1000 * k / FS) + 0.5 * np.cos(2 * np.pi * 7000 * k / FS + 1)


def test_each_undoes_the_other() -> None:
    x = _message(500)
    np.testing.assert_allclose(sf.fm_deemphasis(sf.fm_preemphasis(x, 75e-6, FS), 75e-6, FS), x,
                               rtol=0, atol=1e-12)  # fmt: skip
    np.testing.assert_allclose(sf.fm_preemphasis(sf.fm_deemphasis(x, 50e-6, FS), 50e-6, FS), x,
                               rtol=0, atol=1e-12)  # fmt: skip


@pytest.mark.parametrize("f", [100.0, 2122.0, 10000.0])
def test_deemphasis_gain_is_the_one_pole_response(f: float) -> None:
    tau = 75e-6
    a = math.exp(-1 / (tau * FS))
    w = 2 * math.pi * f / FS
    n = np.arange(4000)
    y = sf.fm_deemphasis(np.cos(w * n), tau, FS)[2000:]
    h = (1 - a) / (1 - a * np.exp(-1j * w))
    np.testing.assert_allclose(y, np.abs(h) * np.cos(w * n[2000:] + np.angle(h)), atol=1e-12)


def test_deemphasis_has_unit_dc_gain_and_the_analog_corner_at_low_rates() -> None:
    tau, fs = 75e-6, 10e6
    a = math.exp(-1 / (tau * fs))
    corner = 1 / (2 * math.pi * tau)
    h = (1 - a) / abs(1 - a * np.exp(-2j * math.pi * corner / fs))
    assert abs(h - 1 / math.sqrt(2)) < 1e-4
    np.testing.assert_allclose(sf.fm_deemphasis(np.ones(20000), tau, fs)[-1], 1.0, atol=1e-12)


def test_step_and_impulse_by_hand() -> None:
    a, c = math.exp(-0.5), -math.expm1(-0.5)
    np.testing.assert_allclose(sf.fm_deemphasis(np.ones(6), 1e-3, 2000.0),
                               1 - a ** np.arange(1, 7), rtol=0, atol=1e-15)  # fmt: skip
    np.testing.assert_allclose(sf.fm_preemphasis([1.0, 0, 0], 1e-3, 2000.0),
                               [1 / c, -a / c, 0], rtol=0, atol=1e-15)  # fmt: skip


def test_a_long_time_constant_keeps_its_precision() -> None:
    # T = 1e-12: 1 - e^-T computed directly would keep only about 4 digits
    y = sf.fm_deemphasis([1.0, 0.0], 1e6, 1e6)
    np.testing.assert_allclose(y, [1e-12 - 5e-25, (1e-12 - 5e-25) * (1 - 1e-12)], rtol=1e-15)


def test_empty_in_empty_out() -> None:
    assert sf.fm_deemphasis([], 75e-6, FS).shape == (0,)
    assert sf.fm_preemphasis([], 75e-6, FS).shape == (0,)


@pytest.mark.parametrize("op", [sf.fm_deemphasis, sf.fm_preemphasis])
@pytest.mark.parametrize(
    ("kwargs", "match"),
    [
        ({"time_constant": 0.0}, "time_constant"),
        ({"time_constant": -1.0}, "time_constant"),
        ({"sample_rate": math.inf}, "sample_rate"),
        ({"message": [1.0, math.nan]}, "message"),
        ({"message": [1j]}, "message"),
        ({"message": [[1.0]]}, "message"),
        ({"time_constant": 1e200, "sample_rate": 1e200}, "finite"),
        ({"time_constant": 1e-200, "sample_rate": 1e-200}, "positive"),
    ],
)
def test_bad_arguments(op: object, kwargs: dict[str, object], match: str) -> None:
    args: dict[str, object] = {"message": [1.0, 2.0], "time_constant": 75e-6, "sample_rate": FS}
    with pytest.raises(ValueError, match=match):
        op(**(args | kwargs))  # type: ignore[operator]


def test_preemphasis_past_the_doubles() -> None:
    with pytest.raises(ValueError, match="past the doubles"):
        sf.fm_preemphasis([1e300], 1.0, 1e10)
