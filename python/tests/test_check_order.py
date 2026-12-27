"""Modulation checks its arguments in the same order in both languages, so a call with two bad
arguments names the same one: the scalars before the samples, a bit's value before the bit
count (ADR 0985); the channels check a seed after the arguments the first draw needs (ADR 0988)."""

from __future__ import annotations

import math
from collections.abc import Callable

import numpy as np
import pytest

import signalforge as sf

DEMAPPERS = ["bpsk", "pam4", "pam8", "qpsk", "psk8", "psk16", "qam16", "qam64", "qam256"]


@pytest.mark.parametrize("name", DEMAPPERS)
def test_noise_variance_is_checked_before_the_symbols(name: str) -> None:
    with pytest.raises(ValueError, match="noise_variance"):
        getattr(sf, f"{name}_demap_llr")([[math.nan]], -1.0)


def test_analog_scales_are_checked_before_the_message() -> None:
    with pytest.raises(ValueError, match="modulation_index"):
        sf.am_modulate([[math.nan]], -1.0)
    with pytest.raises(ValueError, match="sample_rate"):
        sf.fm_modulate([[math.nan]], 1.0, -1.0)
    with pytest.raises(ValueError, match="deviation"):
        sf.pm_modulate([[math.nan]], -1.0)


def test_bit_values_are_checked_before_the_bit_count() -> None:
    with pytest.raises(ValueError, match="bits must be 0 or 1"):
        sf.psk8_map([2])
    with pytest.raises(ValueError, match="bits must be 0 or 1"):
        sf.fsk_modulate([2, 0], 4, 8, 2.0**60)


def test_channel_seeds_are_checked_after_the_arguments_the_first_draw_needs() -> None:
    """The order C# matches (ADR 0988)."""
    x = np.ones(2, dtype=np.complex128)
    m0 = {"num_sinusoids": 0}
    cases: list[tuple[str, Callable[[], object]]] = [
        ("signal", lambda: sf.awgn(x, 10.0, seed=-1, signal_power=-1.0)),
        ("seed", lambda: sf.awgn(x, -1e10, seed=-1)),
        ("linewidth", lambda: sf.phase_noise(x, -1.0, 8.0, seed=-1)),
        ("past the doubles", lambda: sf.phase_noise(x, 1.0, 5e-324, seed=-1)),
        ("block_length", lambda: sf.rician_fading(x, 1.0, 0, seed=-1)),
        ("seed", lambda: sf.rician_fading(x, math.inf, 1, seed=-1)),
        ("num_sinusoids", lambda: sf.doppler_fading(x, 1.0, 8.0, seed=-1, **m0)),
        ("seed", lambda: sf.doppler_fading(x, -1.0, 8.0, seed=-1)),
        (
            "num_sinusoids",
            lambda: sf.rician_doppler_fading(x, 1.0, 8.0, 1.0, seed=-1, **m0),
        ),
        ("seed", lambda: sf.rician_doppler_fading(x, -1.0, 8.0, 1.0, seed=-1)),
        (
            "num_sinusoids",
            lambda: sf.doppler_multipath(x, [0], [1.0], 1.0, 8.0, seed=-1, **m0),
        ),
        ("seed", lambda: sf.doppler_multipath(x, [0], [1.0], -1.0, 8.0, seed=-1)),
        ("noise_power", lambda: sf.class_a_noise(x, -1.0, 0.1, 0.1, seed=-1)),
        ("half_width", lambda: sf.clock_jitter(x, 0.1, seed=-1, half_width=0)),
    ]
    for word, call in cases:
        with pytest.raises(ValueError, match=word):
            call()


def test_amplifiers_check_each_parameter_in_turn() -> None:
    """In the order of the parameters, each in full, as C# does (ADR 0989)."""
    x = np.ones(2, dtype=np.complex128)
    nan = math.nan
    cases: list[tuple[str, Callable[[], object]]] = [
        ("alpha_a", lambda: sf.saleh_amplifier(x, 0.0, 1.0, 1.0, nan)),
        ("beta_a", lambda: sf.saleh_amplifier(x, 1.0, -1.0, nan, 1.0)),
        ("alpha_phi", lambda: sf.saleh_amplifier(x, 1.0, 1.0, nan, -1.0)),
        ("gain", lambda: sf.rapp_amplifier(x, 0.0, 1.0, nan)),
        ("gain", lambda: sf.rapp_amplifier(x, 0.0, nan, 1.0)),
        ("saturation", lambda: sf.rapp_amplifier(x, 1.0, 0.0, nan)),
        ("x1", lambda: sf.ghorbani_amplifier(x, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, nan)),
        ("x3", lambda: sf.ghorbani_amplifier(x, 1.0, 1.0, -1.0, nan, 1.0, 1.0, 1.0, 1.0)),
        ("x4", lambda: sf.ghorbani_amplifier(x, 1.0, 1.0, 1.0, nan, 1.0, 0.0, 1.0, 1.0)),
        ("y1", lambda: sf.ghorbani_amplifier(x, 1.0, 1.0, 1.0, 1.0, nan, 0.0, 1.0, 1.0)),
        ("y3", lambda: sf.ghorbani_amplifier(x, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, -1.0, nan)),
    ]
    for word, call in cases:
        with pytest.raises(ValueError, match=f"^{word} "):
            call()


def test_multipath_clock_drift_and_fit_check_in_turn() -> None:
    """Every delay before every gain; each ppm, then each count, in full (ADR 0990)."""
    x = np.ones(4, dtype=np.complex128)
    cases: list[tuple[str, Callable[[], object]]] = [
        ("delays", lambda: sf.multipath(x, [0, -1], [math.nan, 1.0])),
        ("ppm_start", lambda: sf.clock_drift(x, 2e5, math.nan)),
        ("orders", lambda: sf.memory_polynomial_fit(x, x, 0, -1)),
        ("orders", lambda: sf.memory_polynomial_fit(x, x, 0, 1)),
        ("delays", lambda: sf.memory_polynomial_fit(x, x, 1, 0)),
    ]
    for word, call in cases:
        with pytest.raises(ValueError, match=f"^{word} "):
            call()


def test_units_check_each_argument_in_turn() -> None:
    """The scale before the value; each frequency in full, min before max (ADR 1001)."""
    nan = math.nan
    cases: list[tuple[str, Callable[[], object]]] = [
        ("scale", lambda: sf.hz_to_mel(nan, scale="bad")),
        ("scale", lambda: sf.mel_to_hz(-1.0, scale="bad")),
        ("min_frequency", lambda: sf.erb_space(nan, nan, 3)),
        ("min_frequency", lambda: sf.erb_space(-1.0, 1.0, 3)),
        ("max_frequency", lambda: sf.erb_space(2.0, 1.0, 3)),
        ("max_frequency", lambda: sf.erb_space(1.0, math.inf, 3)),
        ("min_frequency", lambda: sf.octave_bands(3, 0.0, nan)),
        ("min_frequency", lambda: sf.octave_bands(3, nan, 1.0)),
        ("max_frequency", lambda: sf.octave_bands(3, 2.0, 1.0)),
        ("max_frequency", lambda: sf.octave_bands(3, 1.0, nan)),
    ]
    for word, call in cases:
        with pytest.raises(ValueError, match=f"^{word} "):
            call()
