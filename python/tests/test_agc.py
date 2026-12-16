"""Automatic gain control (conventions: Synchronization, Automatic gain control; ADR 0922)."""

import math

import numpy as np
import pytest

import signalforge as sf


def test_constant_envelope_closed_form() -> None:
    x = np.full(60, 0.3 - 0.4j)
    r = sf.agc(x, 0.2)
    n = np.arange(60)
    want = 2 - 0.9**n
    assert np.allclose(r.gains, want, rtol=1e-12, atol=1e-12)
    assert np.allclose(r.samples, want * x, rtol=1e-12, atol=1e-12)


def test_settles_on_the_reference() -> None:
    n = np.arange(6000)
    x = 0.01 * np.exp(1j * 0.37 * n)
    r = sf.agc(x, 0.5, reference=0.8, gain=1.0)
    assert abs(r.samples[-1]) == pytest.approx(0.8, rel=1e-9, abs=1e-12)
    assert r.gains[-1] == pytest.approx(80.0, rel=1e-9, abs=1e-12)


def test_upper_limit_holds() -> None:
    r = sf.agc(np.full(30, 1e-3), 0.5, max_gain=7.0)
    assert r.gains.max() == 7.0
    assert np.all(r.gains[np.argmax(r.gains) :] == 7.0)


def test_floor_at_zero() -> None:
    r = sf.agc([1.0, -1.0, 2.0, 0.5], 3.0, reference=0.0)
    assert r.gains.tolist() == [1.0, 0.0, 0.0, 0.0]
    assert r.samples.tolist() == [1.0, 0.0, 0.0, 0.0]


def test_step_by_hand() -> None:
    # g0 = 2: y0 = 2 (3+4j) = 6+8j, |y0| = 10; g1 = 2 + 0.01 (1 - 10) = 1.91
    r = sf.agc([3 + 4j, 1.0], 0.01, gain=2.0)
    assert r.samples[0] == 6 + 8j
    assert r.gains[1] == pytest.approx(1.91, rel=1e-15, abs=0)
    assert r.samples[1] == pytest.approx(1.91, rel=1e-15, abs=0)


def test_rate_zero_is_a_fixed_gain() -> None:
    r = sf.agc([0.5, -2.0, 3j], 0.0, gain=2.5)
    assert r.gains.tolist() == [2.5, 2.5, 2.5]
    assert r.samples.tolist() == [1.25, -5.0, 7.5j]


def test_types_and_empty() -> None:
    r = sf.agc([1, 2, 3], 0.1)
    assert r.samples.dtype == np.complex128
    assert r.gains.dtype == np.float64
    e = sf.agc([], 0.1)
    assert e.samples.shape == (0,)
    assert e.gains.shape == (0,)


def test_gain_at_the_limit_is_allowed() -> None:
    r = sf.agc([1.0], 0.1, gain=2.0, max_gain=2.0)
    assert r.gains.tolist() == [2.0]


@pytest.mark.parametrize(
    ("args", "kwargs", "start"),
    [
        (([[1.0, 2.0]], 0.1), {}, "samples"),
        (([1.0, math.nan], 0.1), {}, "samples"),
        (([1.0, math.inf * 1j], 0.1), {}, "samples"),
        (([1.0], -0.1), {}, "rate"),
        (([1.0], math.nan), {}, "rate"),
        (([1.0], True), {}, "rate"),
        (([1.0], 0.1), {"reference": -1.0}, "reference"),
        (([1.0], 0.1), {"reference": math.inf}, "reference"),
        (([1.0], 0.1), {"gain": -1.0}, "gain"),
        (([1.0], 0.1), {"gain": math.nan}, "gain"),
        (([1.0], 0.1), {"max_gain": 0.0}, "max_gain"),
        (([1.0], 0.1), {"max_gain": -1.0}, "max_gain"),
        (([1.0], 0.1), {"max_gain": math.inf}, "max_gain"),
        (([1.0], 0.1), {"gain": 3.0, "max_gain": 2.0}, "gain"),
        (([math.nan], -1.0), {}, "samples"),
        (([1.0], -1.0), {"reference": -1.0}, "rate"),
        (([1.0], 0.1), {"reference": -1.0, "gain": -1.0}, "reference"),
        (([1.0], 0.1), {"gain": -1.0, "max_gain": 0.0}, "gain"),
    ],
)
def test_bad_arguments(args: tuple[object, ...], kwargs: dict[str, object], start: str) -> None:
    with pytest.raises(ValueError, match=f"^{start}"):
        sf.agc(*args, **kwargs)  # type: ignore[arg-type]
