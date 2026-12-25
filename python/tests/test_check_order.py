"""Modulation checks its arguments in the same order in both languages, so a call with two bad
arguments names the same one: the scalars before the samples, a bit's value before the bit
count (ADR 0985)."""

from __future__ import annotations

import math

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
