"""Scalar arguments that must be real numbers refuse strings, bytes and bools, as `real` does."""

from __future__ import annotations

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
    "Signal.sample_rate": lambda v: sf.Signal(_X, v),  # type: ignore[arg-type]
    "Signal.impedance": lambda v: sf.Signal(_X, 1.0, impedance=v),  # type: ignore[arg-type]
    "Signal.center_frequency": lambda v: sf.Signal(_X, 1.0, center_frequency=v),  # type: ignore[arg-type]
    "Signal.time_origin": lambda v: sf.Signal(_X, 1.0, time_origin=v),  # type: ignore[arg-type]
}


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
