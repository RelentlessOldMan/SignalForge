"""Scalar arguments that must be real numbers refuse strings, bytes and bools, as `real` does."""

from __future__ import annotations

import math
from collections.abc import Callable

import numpy as np
import pytest

import signalforge as sf

_X = np.sin(0.3 * np.arange(256.0))

CALLS: dict[str, Callable[[object], object]] = {
    "clark_evans_ratio.density": lambda v: sf.clark_evans_ratio([0.5, 1.0], v),  # type: ignore[arg-type]
    "clark_evans_z.density": lambda v: sf.clark_evans_z([0.5, 1.0], v),  # type: ignore[arg-type]
    "pielou_nonrandomness.density": lambda v: sf.pielou_nonrandomness([0.5, 1.0], v),  # type: ignore[arg-type]
    "temporal_centroid.sample_rate": lambda v: sf.temporal_centroid(_X, v),  # type: ignore[arg-type]
    "time_weighting.sample_rate": lambda v: sf.time_weighting(_X, v, 0.125),  # type: ignore[arg-type]
    "time_weighting.time_constant": lambda v: sf.time_weighting(_X, 8.0, v),  # type: ignore[arg-type]
    "autocorrelation_pitch.sample_rate": lambda v: sf.autocorrelation_pitch(_X, v, 0.5, 2.0),  # type: ignore[arg-type]
    "autocorrelation_pitch.min_frequency": lambda v: sf.autocorrelation_pitch(_X, 64.0, v, 20.0),  # type: ignore[arg-type]
    "autocorrelation_pitch.max_frequency": lambda v: sf.autocorrelation_pitch(_X, 64.0, 1.0, v),  # type: ignore[arg-type]
    "cepstrum_pitch.sample_rate": lambda v: sf.cepstrum_pitch(_X, v, 0.5, 2.0),  # type: ignore[arg-type]
    "cepstrum_pitch.min_frequency": lambda v: sf.cepstrum_pitch(_X, 64.0, v, 20.0),  # type: ignore[arg-type]
    "cepstrum_pitch.max_frequency": lambda v: sf.cepstrum_pitch(_X, 64.0, 1.0, v),  # type: ignore[arg-type]
    "tone.sample_rate": lambda v: sf.tone(v, 4, 0.1),  # type: ignore[arg-type]
    "multitone.sample_rate": lambda v: sf.multitone(v, 4, [0.1]),  # type: ignore[arg-type]
    "frequency_offset.sample_rate": lambda v: sf.frequency_offset(_X, 0.1, v),  # type: ignore[arg-type]
    "frequency_drift.sample_rate": lambda v: sf.frequency_drift(_X, 0.1, 0.0, v),  # type: ignore[arg-type]
    "phase_noise.sample_rate": lambda v: sf.phase_noise(_X, 0.01, v, seed=1),  # type: ignore[arg-type]
    "fft_frequencies.sample_rate": lambda v: sf.fft_frequencies(4, v),  # type: ignore[arg-type]
    "awgn.signal_power": lambda v: sf.awgn(_X + 0j, 10.0, seed=1, signal_power=v),  # type: ignore[arg-type]
    "vrms_to_dbm.impedance": lambda v: sf.vrms_to_dbm(1.0, v),  # type: ignore[arg-type]
    "dbm_to_vrms.impedance": lambda v: sf.dbm_to_vrms(1.0, v),  # type: ignore[arg-type]
    "erb_space.min_frequency": lambda v: sf.erb_space(v, 100.0, 3),  # type: ignore[arg-type]
    "erb_space.max_frequency": lambda v: sf.erb_space(1.0, v, 3),  # type: ignore[arg-type]
    "octave_bands.min_frequency": lambda v: sf.octave_bands(3, v, 1000.0),  # type: ignore[arg-type]
    "octave_bands.max_frequency": lambda v: sf.octave_bands(3, 1.0, v),  # type: ignore[arg-type]
    "Signal.sample_rate": lambda v: sf.Signal(_X, v),  # type: ignore[arg-type]
    "Signal.impedance": lambda v: sf.Signal(_X, 1.0, impedance=v),  # type: ignore[arg-type]
    "Signal.center_frequency": lambda v: sf.Signal(_X, 1.0, center_frequency=v),  # type: ignore[arg-type]
    "Signal.time_origin": lambda v: sf.Signal(_X, 1.0, time_origin=v),  # type: ignore[arg-type]
    # the channel's own scalars (ADR 0987)
    "awgn.es_n0_db": lambda v: sf.awgn(_X + 0j, v, seed=1),  # type: ignore[arg-type]
    "frequency_offset.offset_hz": lambda v: sf.frequency_offset(_X, v, 8.0),  # type: ignore[arg-type]
    "frequency_offset.phase": lambda v: sf.frequency_offset(_X, 0.1, 8.0, v),  # type: ignore[arg-type]
    "frequency_drift.offset_hz": lambda v: sf.frequency_drift(_X, v, 0.0, 8.0),  # type: ignore[arg-type]
    "frequency_drift.rate_hz_per_s": lambda v: sf.frequency_drift(_X, 0.1, v, 8.0),  # type: ignore[arg-type]
    "frequency_drift.phase": lambda v: sf.frequency_drift(_X, 0.1, 0.0, 8.0, v),  # type: ignore[arg-type]
    "phase_noise.linewidth_hz": lambda v: sf.phase_noise(_X, v, 8.0, seed=1),  # type: ignore[arg-type]
    "iq_imbalance.gain_db": lambda v: sf.iq_imbalance(_X, v, 0.1),  # type: ignore[arg-type]
    "iq_imbalance.phase": lambda v: sf.iq_imbalance(_X, 1.0, v),  # type: ignore[arg-type]
    "iq_image_rejection_db.gain_db": lambda v: sf.iq_image_rejection_db(v, 0.1),  # type: ignore[arg-type]
    "iq_image_rejection_db.phase": lambda v: sf.iq_image_rejection_db(1.0, v),  # type: ignore[arg-type]
}

#: The channel scalars, each computed in double from an np.float32 (ADR 0987).
CHANNEL = [
    n
    for n in CALLS
    if n.split(".")[0]
    in {
        "awgn",
        "frequency_offset",
        "frequency_drift",
        "phase_noise",
        "iq_imbalance",
        "iq_image_rejection_db",
    }
    and n.split(".")[1] != "sample_rate"
]


#: Arguments where None means "not given".
OPTIONAL = {"awgn.signal_power", "Signal.impedance"}


@pytest.mark.parametrize("name", sorted(CALLS))
@pytest.mark.parametrize(
    "bad",
    [
        "4",
        b"4",
        True,
        np.True_,
        None,
        [4.0],
        np.array([4.0]),
        4 + 0j,
        pytest.param(10**400, id="huge_int"),
    ],
)
def test_rejects_non_numbers(name: str, bad: object) -> None:
    if bad is None and name in OPTIONAL:
        return
    with pytest.raises(ValueError):
        CALLS[name](bad)


@pytest.mark.parametrize("name", sorted(CALLS))
def test_accepts_numbers(name: str) -> None:
    for good in [4, 4.0, np.float32(4.0), np.int64(4)]:
        CALLS[name](good)


@pytest.mark.parametrize("name", CHANNEL)
def test_channel_float32_scalars_compute_in_double(name: str) -> None:
    v = np.float32(0.3)
    np.testing.assert_array_equal(CALLS[name](v), CALLS[name](float(v)))


THEORY = sorted(n for n in sf.__all__ if n.endswith("_theory"))


@pytest.mark.parametrize("name", THEORY)
@pytest.mark.parametrize(
    "bad",
    [
        "4",
        b"4",
        True,
        np.True_,
        None,
        [4.0],
        np.array([4.0]),
        4 + 0j,
        math.nan,
        pytest.param(10**400, id="huge_int"),
        pytest.param(-(10**400), id="huge_negative_int"),
    ],
)
def test_theory_eb_n0_db_refuses_what_a_double_cannot_hold(name: str, bad: object) -> None:
    """As C#'s double: no bools, strings, complex numbers, NaN or huge ints (ADR 0996)."""
    with pytest.raises(ValueError, match="eb_n0_db"):
        getattr(sf, name)(bad)


@pytest.mark.parametrize("name", THEORY)
def test_theory_eb_n0_db_is_computed_in_double(name: str) -> None:
    """A float32 is the same number as a double, and is computed as one (ADR 0996); the result
    is a Python float, since a float32 compares equal to a double it rounds to."""
    f = getattr(sf, name)
    for v in (np.float32(7.3), np.float32(390.0), np.float32(3100.0), np.float32(-np.inf)):
        r = f(v)
        assert type(r) is float and r == f(float(v))
    for w in (4, np.int64(4), np.inf, -np.inf):
        f(w)


@pytest.mark.parametrize(
    "bad",
    ["1", b"1", True, np.True_, None, [1.0], np.array([1.0]), pytest.param(10**400, id="huge")],
)
def test_dc_offset_refuses_non_numbers(bad: object) -> None:
    with pytest.raises(ValueError, match="offset"):
        sf.dc_offset(_X, bad)  # type: ignore[arg-type]


def test_dc_offset_takes_complex_numbers_and_adds_in_double() -> None:
    for good in (1, 0.5, np.float32(0.5), 1 + 2j, np.complex64(1 + 2j)):
        sf.dc_offset(_X, good)  # type: ignore[arg-type]
    y = sf.dc_offset(np.array([1.0], dtype=np.float32), 0.1)
    assert y[0] == 1.1 + 0j
