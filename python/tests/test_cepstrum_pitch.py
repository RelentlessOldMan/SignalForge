"""Cepstrum pitch (conventions: Cepstrum pitch; ADR 0152)."""

from __future__ import annotations

import numpy as np
import pytest

import signalforge as sf

FS = 8000.0
PERIOD = 40


def pulse_train() -> np.ndarray:
    # 401 samples: not a whole number of periods, so no bin of the spectrum is 0.
    x = np.zeros(401)
    x[::PERIOD] = 1.0
    return np.convolve(x, [1.0, 0.6, 0.2])[:401]


def test_pulse_train_is_found_at_its_period() -> None:
    p = sf.cepstrum_pitch(pulse_train(), FS, 80.0, 400.0)
    assert round(p.quefrency) == PERIOD
    assert p.frequency == pytest.approx(FS / PERIOD, rel=2e-2, abs=0)
    assert p.strength > 0


def test_scaling_leaves_it_unchanged() -> None:
    a = sf.cepstrum_pitch(pulse_train(), FS, 80.0, 400.0)
    b = sf.cepstrum_pitch(-5.0 * pulse_train(), FS, 80.0, 400.0)
    assert (b.frequency, b.quefrency, b.strength) == pytest.approx(
        (a.frequency, a.quefrency, a.strength), abs=1e-12
    )


def test_samples_near_the_largest_double_give_the_same_pitch() -> None:
    # ADR 0822: the spectrum passed the doubles; times 2^1023 the scaled samples are the
    # originals, so the result is the same to the bit
    a = sf.cepstrum_pitch(pulse_train(), FS, 80.0, 400.0)
    b = sf.cepstrum_pitch(np.ldexp(pulse_train(), 1023), FS, 80.0, 400.0)
    assert (b.frequency, b.quefrency, b.strength) == (a.frequency, a.quefrency, a.strength)


def test_complex_is_rejected() -> None:
    with pytest.raises(ValueError, match="real"):
        sf.cepstrum_pitch(pulse_train() + 0j, FS, 80.0, 400.0)


@pytest.mark.parametrize(
    ("fs", "fmin", "fmax"), [(1.0, 1e-320, 1.0), (1e-300, 1.0, 1e300), (1e-300, 1e300, 1e300)]
)
def test_lags_past_the_doubles_or_below_1_are_rejected(fs: float, fmin: float, fmax: float) -> None:
    # ADR 0833: fs/fmin past the doubles raised OverflowError, and fs/fmax of 0 gave lag 0, which
    # divided by 0
    x = np.sin(np.arange(64) * 0.3)
    with pytest.raises(ValueError):
        sf.cepstrum_pitch(x, fs, fmin, fmax)
