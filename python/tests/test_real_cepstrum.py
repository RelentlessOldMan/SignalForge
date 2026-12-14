"""Real cepstrum (conventions: Real cepstrum; ADR 0151)."""

from __future__ import annotations

import numpy as np
import pytest

import signalforge as sf

RNG = np.random.default_rng(151)
DYADIC = [0.25, -1.25, 0.75, 2.125, -0.375, 0.0625, 1.75, -0.875, 0.625]
PERIOD = 40


def pulse_train() -> np.ndarray:
    # 401 samples: not a whole number of periods, so no bin of the spectrum is 0.
    x = np.zeros(401)
    x[::PERIOD] = 1.0
    return np.convolve(x, [1.0, 0.6, 0.2])[:401]


def test_pulse_train_peaks_at_its_period() -> None:
    c = sf.real_cepstrum(pulse_train())
    assert 20 + int(np.argmax(c[20:200])) == PERIOD


def test_result_is_real_and_even() -> None:
    c = sf.real_cepstrum(RNG.standard_normal(33), 64)
    assert c.dtype == np.float64 and c.shape == (64,)
    assert c[1:] == pytest.approx(c[1:][::-1], abs=1e-12)


def test_complex_is_rejected() -> None:
    with pytest.raises(ValueError, match="real"):
        sf.real_cepstrum([1.0 + 1j, 0.5])


@pytest.mark.parametrize("j", [1022, -1040])
def test_scaled_samples_shift_only_quefrency_zero(j: int) -> None:
    # ADR 0822: |X| times 2^j adds j ln 2 to every log, so only c[0] moves; near the largest
    # double a bin passed it, and subnormal bins lost digits
    x = np.array(DYADIC)  # exact at every scale used
    c = sf.real_cepstrum(x, 16)
    got = sf.real_cepstrum(np.ldexp(x, j), 16)
    assert got[0] == pytest.approx(c[0] + j * np.log(2), rel=1e-14, abs=0)
    assert got[1:] == pytest.approx(c[1:], abs=1e-13)
