from collections.abc import Callable
from typing import Any

import numpy as np
import pytest
from numpy.typing import NDArray

from signalforge import waveforms


def test_tone_power_and_frequency() -> None:
    fs, n, f = 1000.0, 1000, 125.0
    x = waveforms.tone(fs, n, f, amplitude=3.0)
    assert np.mean(np.abs(x) ** 2) == pytest.approx(9.0)
    k = int(np.argmax(np.abs(np.fft.fft(x))))
    assert k * fs / n == pytest.approx(f)


def test_real_tone_is_real_part_of_complex() -> None:
    c = waveforms.tone(48000, 64, 1000, 0.5, 0.3)
    r = waveforms.tone(48000, 64, 1000, 0.5, 0.3, complex=False)
    assert r.dtype == np.float64
    np.testing.assert_allclose(r, c.real, atol=1e-15)


@pytest.mark.parametrize("order", sorted(waveforms.PRBS_TAPS))
def test_prbs_is_maximal_length(order: int) -> None:
    if order > 20:
        pytest.skip("full period too long for a unit test")
    period = 2**order - 1
    bits = waveforms.prbs(order, 2 * period)
    assert int(bits[:period].sum()) == 2 ** (order - 1)
    np.testing.assert_array_equal(bits[:period], bits[period:])
    # No shorter period: the all-ones run of length `order` appears once per period.
    run = np.convolve(bits[:period], np.ones(order, dtype=int), "valid")
    assert int(np.count_nonzero(run == order)) == 1


def test_prbs_long_orders_start_with_seed() -> None:
    for order in (23, 31):
        bits = waveforms.prbs(order, order + 5)
        assert bits[:order].all()


def test_prbs_invert_and_seed() -> None:
    a = waveforms.prbs(9, 100)
    np.testing.assert_array_equal(waveforms.prbs(9, 100, invert=True), 1 - a)
    with pytest.raises(ValueError):
        waveforms.prbs(9, 10, seed=1 << 9)
    assert waveforms.prbs(7, 0).size == 0


@pytest.mark.parametrize("bad", [2.5, 3.0, "3", -1])
def test_counts_must_be_non_negative_integers(bad: Any) -> None:
    with pytest.raises(ValueError):
        waveforms.tone(8, bad, 1)
    with pytest.raises(ValueError):
        waveforms.prbs(7, 10, seed=bad)
    with pytest.raises(ValueError):
        waveforms.prbs(7, bad)


def test_numpy_integers_are_accepted_as_counts() -> None:
    bits = waveforms.prbs(np.int64(7), np.int32(5))  # type: ignore[arg-type]
    assert bits.tolist() == [1, 1, 1, 1, 1]


@pytest.mark.parametrize("complex_out", [True, False])
def test_multitone_is_the_sum_of_tones(complex_out: bool) -> None:
    f, a, p = [10.0, -37.5, 200.0], [1.0, 0.5, 2.0], [0.1, 2.0, -3.0]
    x = waveforms.multitone(1000.0, 57, f, a, p, complex=complex_out)
    expected = sum(
        waveforms.tone(1000.0, 57, fk, ak, pk, complex=complex_out)
        for fk, ak, pk in zip(f, a, p, strict=True)
    )
    assert np.allclose(x, expected, rtol=0, atol=1e-14)
    assert x.dtype == (np.complex128 if complex_out else np.float64)
    ones = waveforms.multitone(1000.0, 8, f, complex=complex_out)
    assert np.allclose(
        ones, waveforms.multitone(1000.0, 8, f, [1, 1, 1], [0, 0, 0], complex=complex_out)
    )


def test_newman_phases_lower_the_crest_factor() -> None:
    k = 32
    f = np.arange(1, k + 1, dtype=np.float64)

    def crest(phases: Any) -> float:
        x = waveforms.multitone(1024.0, 1024, f, phases=phases)
        return float(np.max(np.abs(x)) / np.sqrt(np.mean(np.abs(x) ** 2)))

    assert crest(None) == pytest.approx(np.sqrt(k), rel=1e-12, abs=0)  # all peak together at n = 0
    assert crest(waveforms.newman_phases(k)) < 0.4 * crest(None)


def test_chirp_instantaneous_frequency_is_linear() -> None:
    fs, n, f0, f1 = 1e4, 500, -1500.0, 2500.0
    x = waveforms.chirp(fs, n, f0, f1)
    inst = np.angle(x[1:] * np.conj(x[:-1])) * fs / (2 * np.pi)
    assert np.allclose(inst, f0 + (f1 - f0) * (np.arange(n - 1) + 0.5) / n, rtol=0, atol=1e-8)
    real = waveforms.chirp(fs, n, f0, f1, 2.0, 0.3, complex=False)
    assert np.allclose(real, (2 * waveforms.chirp(fs, n, f0, f1, 1.0, 0.3)).real, atol=1e-13)


def test_chirps_join_without_a_frequency_jump() -> None:
    fs, n = 1000.0, 200
    first = waveforms.chirp(fs, n, 10.0, 90.0)
    theta_end = 2 * np.pi * (10.0 * n / fs + (90.0 - 10.0) * (n / fs) / 2)
    second = waveforms.chirp(fs, n, 90.0, 10.0, phase=theta_end)
    x = np.concatenate([first, second])
    inst = np.angle(x[1:] * np.conj(x[:-1])) * fs / (2 * np.pi)
    assert np.max(np.abs(np.diff(inst))) < 0.5  # 80 Hz over 200 samples is 0.4 Hz a sample


def test_constant_chirp_is_a_tone() -> None:
    assert np.allclose(
        waveforms.chirp(48e3, 64, 1e3, 1e3, 0.5, 1.0),
        waveforms.tone(48e3, 64, 1e3, 0.5, 1.0),
        atol=1e-14,
    )


@pytest.mark.parametrize(
    "args",
    [
        (1e-300, 4, 1e10, 1e10),
        (1e-300, 1, 1e10, 0.0),
        (1.0, 4, 1e308, 1e308),
        (1.0, 4, 1.5e308, -1.5e308),
        (1.0, 4, 2e307, 2e307, 1.0, 1.7e308),
    ],
)
@pytest.mark.parametrize("cplx", [True, False])
def test_chirp_phase_overflow_rejected(args: tuple[float, ...], cplx: bool) -> None:
    # ADR 0866: a phase past the doubles gave NaN samples
    with pytest.raises(ValueError, match="past the doubles"):
        waveforms.chirp(*args, complex=cplx)  # type: ignore[arg-type]
    # huge but finite still works
    assert np.isfinite(waveforms.chirp(1.0, 4, 1e300, -1e300, complex=cplx)).all()


@pytest.mark.parametrize("args", [(1e308, 4, 0.5), (1e308, 4, -1e-300), (1e308, 1, 0.5, 1.0, 0.25)])
def test_dpw_scale_overflow_rejected(args: tuple[float, ...]) -> None:
    # ADR 0867: fs/f/4 past the doubles gave NaN samples
    with pytest.raises(ValueError, match="past the doubles"):
        waveforms.dpw_sawtooth(*args)  # type: ignore[arg-type]
    assert np.isfinite(waveforms.dpw_sawtooth(1e300, 4, 1.0)).all()


@pytest.mark.parametrize(
    "name", ["bandlimited_sawtooth", "bandlimited_square", "bandlimited_triangle"]
)
@pytest.mark.parametrize("fs, f", [(2.0**21 + 4, 1.0), (1e308, 1.0), (1e308, -1e-300)])
def test_bandlimited_harmonic_limit(name: str, fs: float, f: float) -> None:
    # ADR 0868: more than 2^20 harmonics ran for ever, or raised OverflowError
    with pytest.raises(ValueError, match="harmonics"):
        getattr(waveforms, name)(fs, 4, f)


def test_bandlimited_harmonic_limit_is_inclusive() -> None:
    # fs/2 = 2^20 + 1, f = 1: exactly 2^20 harmonics, still allowed
    assert waveforms.bandlimited_sawtooth(2097154.0, 1, 1.0).shape == (1,)


@pytest.mark.parametrize(
    "fs, f, sync", [(1.0, 1e308, 0.3), (8000.0, -1e308, 0.5), (1e308, 1e308, 0.5)]
)
def test_hard_sync_ratio_overflow_rejected(fs: float, f: float, sync: float) -> None:
    # ADR 0869: frequency/sync_frequency past the doubles gave NaN samples
    with pytest.raises(ValueError, match="past the doubles"):
        waveforms.hard_sync_sawtooth(fs, 4, f, sync)
    assert np.isfinite(waveforms.hard_sync_sawtooth(fs, 4, 1e300, sync)).all()


@pytest.mark.parametrize("delay", [-13, -1, 0, 3, 1000])
def test_pulse_train_matches_its_definition(delay: int) -> None:
    x = waveforms.pulse_train(100, 7, 3, 1.5, delay)
    n = np.arange(100)
    assert np.array_equal(x, np.where((n - delay) % 7 < 3, 1.5, 0.0))
    assert x.dtype == np.float64


@pytest.mark.parametrize(
    ("call", "args"),
    [
        (waveforms.multitone, (1.0, 4, [])),
        (waveforms.multitone, (1.0, 4, [[0.1]])),
        (waveforms.multitone, (1.0, 4, [0.1j])),
        (waveforms.multitone, (1.0, 4, [np.nan])),
        (waveforms.multitone, (1.0, 4, [0.1], [np.inf])),
        (waveforms.multitone, (1.0, 4, [0.1], None, [0.0, 1.0])),
        (waveforms.multitone, (1.0, 4.0, [0.1])),
        (waveforms.newman_phases, (0,)),
        (waveforms.newman_phases, (2.0,)),
        (waveforms.newman_phases, (True,)),
        (waveforms.chirp, (0.0, 4, 0.0, 1.0)),
        (waveforms.chirp, (1.0, -1, 0.0, 1.0)),
        (waveforms.chirp, (1.0, 4, np.nan, 1.0)),
        (waveforms.chirp, (1.0, 4, 0.0, np.inf)),
        (waveforms.chirp, (1.0, 4, 0.0, 1.0, np.nan)),
        (waveforms.chirp, (1.0, 4, 0.0, 1.0, 1.0, np.inf)),
        (waveforms.pulse_train, (4, 0, 0)),
        (waveforms.pulse_train, (4, 2, 3)),
        (waveforms.pulse_train, (4, 2, -1)),
        (waveforms.pulse_train, (-1, 2, 1)),
        (waveforms.pulse_train, (4, 2, 1, np.nan)),
        (waveforms.pulse_train, (4, 2, 1, 1.0, 0.5)),
        (waveforms.pulse_train, (4, 2, 1, 1.0, True)),
        (waveforms.tone, (1.0, 4, np.nan)),
        (waveforms.tone, (1.0, 4, 0.1, np.inf)),
        (waveforms.tone, (1.0, 4, 0.1, 1.0, np.nan)),
    ],
)
def test_new_generators_reject_bad_arguments(call: Any, args: tuple[Any, ...]) -> None:
    with pytest.raises(ValueError):
        call(*args)


@pytest.mark.parametrize(
    ("period", "width", "delay"),
    [
        (3, 1, -(2**63 - 1)),  # n - delay passed 2^63 and wrapped from n = 1
        (3, 1, 2**63),
        (7, 3, 2**70 + 5),
        (7, 3, -(2**70)),
        (2**63, 3, 2**63 - 2),  # periods past int64 and past 2^62
        (2**70, 2**69, -5),
        (2**62 + 1, 4, 2**62 - 1),
        (2**63, 3, 4),  # the phase wraps to 0 at sample 4
        (2**70, 6, 2**70 + 4),
        (2**63 + 1, 2**63, 3),
    ],
)
def test_pulse_train_takes_any_integer_delay_and_period(
    period: int, width: int, delay: int
) -> None:
    # the definition in Python ints: amplitude where (n - delay) mod period < width
    want = [2.0 if (n - delay) % period < width else 0.0 for n in range(9)]
    assert waveforms.pulse_train(9, period, width, 2.0, delay).tolist() == want


_F32 = {"fs": 44100.7, "f": 1000.3, "f2": 377.9, "a": 0.7, "p": 0.13, "k": 0.31, "b": 0.6}
_DUTY = np.linspace(0.2, 0.8, 64)
#: sample_rate/(2f) = 2^25 + 1.5 at the float32 rate: float32 rounds it down to 2^25
_LOW = float(np.float32(44100.7)) / (2 * (2**25 + 1.5))
_OSCILLATORS: dict[str, Callable[..., NDArray[np.float64]]] = {
    "sawtooth": lambda fs, f, f2, a, p, k, b: waveforms.sawtooth(fs, 64, f, a, p),
    "square": lambda fs, f, f2, a, p, k, b: waveforms.square(fs, 64, f, k, a, p),
    "triangle": lambda fs, f, f2, a, p, k, b: waveforms.triangle(fs, 64, f, a, p),
    "bandlimited_sawtooth": lambda fs, f, f2, a, p, k, b: waveforms.bandlimited_sawtooth(
        fs, 64, f, a, p
    ),
    "bandlimited_square": lambda fs, f, f2, a, p, k, b: waveforms.bandlimited_square(
        fs, 64, f, a, p
    ),
    "bandlimited_triangle": lambda fs, f, f2, a, p, k, b: waveforms.bandlimited_triangle(
        fs, 64, f, a, p
    ),
    "hard_sync_sawtooth": lambda fs, f, f2, a, p, k, b: waveforms.hard_sync_sawtooth(
        fs, 64, f, f2, a
    ),
    "dpw_sawtooth": lambda fs, f, f2, a, p, k, b: waveforms.dpw_sawtooth(fs, 64, f, a, p),
    "polyblep_sawtooth": lambda fs, f, f2, a, p, k, b: waveforms.polyblep_sawtooth(fs, 64, f, a, p),
    "polyblep_square": lambda fs, f, f2, a, p, k, b: waveforms.polyblep_square(fs, 64, f, k, a, p),
    "polyblep_pwm": lambda fs, f, f2, a, p, k, b: waveforms.polyblep_pwm(_DUTY, fs, f, a, p),
    "pwm": lambda fs, f, f2, a, p, k, b: waveforms.pwm(_DUTY, fs, f, a, p),
    "polyblep_triangle": lambda fs, f, f2, a, p, k, b: waveforms.polyblep_triangle(fs, 64, f, a, p),
    "phase_distortion": lambda fs, f, f2, a, p, k, b: waveforms.phase_distortion(
        fs, 64, f, k, a, p
    ),
    "blit": lambda fs, f, f2, a, p, k, b: waveforms.blit(fs, 64, f, a, p),
    "blit.low": lambda fs, f, f2, a, p, k, b: waveforms.blit(fs, 64, _LOW, a, p),
    "feedback_fm": lambda fs, f, f2, a, p, k, b: waveforms.feedback_fm(fs, 64, f, b, a, p),
    "wavetable": lambda fs, f, f2, a, p, k, b: waveforms.wavetable(_DUTY, fs, 64, f, p),
}


@pytest.mark.parametrize("name", sorted(_OSCILLATORS))
def test_oscillators_compute_float32_arguments_in_double(name: str) -> None:
    # np.float32 arguments are the same numbers as doubles, not float32 arithmetic (ADR 0979)
    f32 = {k: np.float32(v) for k, v in _F32.items()}
    got = _OSCILLATORS[name](**f32)
    want = _OSCILLATORS[name](**{k: float(v) for k, v in f32.items()})
    assert got.dtype == np.float64
    np.testing.assert_array_equal(got, want)


@pytest.mark.parametrize(
    "make",
    [
        lambda: waveforms.tone(1.0, 3, 0.0, -1.0),
        lambda: waveforms.chirp(8.0, 3, 0.0, 0.0, -1.0),
        lambda: waveforms.multitone(1.0, 3, [0.0, 0.0], [-1.0, -2.0]),
    ],
)
def test_complex_tones_keep_a_negative_zero_imaginary_part(make: Callable[[], Any]) -> None:
    # A sin(theta) is -0 here, as in C#'s (A cos, A sin); a complex product made it +0 (ADR 0980)
    assert np.signbit(make().imag).all()
