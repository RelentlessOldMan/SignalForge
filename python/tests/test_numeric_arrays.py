"""The array arguments outside the ADR 0621 sweep refuse non-numbers too (ADR 0622)."""

from __future__ import annotations

from collections.abc import Callable
from typing import Any

import numpy as np
import pytest

import signalforge as sf
from signalforge._checks import sample_values

_K = np.arange(64)
_S = list(np.sin(0.3 * _K) + 0.5 * np.cos(0.11 * _K))
_D = list(np.exp(-_K / 4.0))
_DB = list(-1.0 * _K)
_P = [1.0, 2.0, 3.0, 4.0]
_W = [[1.0, 0.5, 0.0, 0.0], [0.0, 0.5, 1.0, 0.5]]
_F = [[1.0, 2.0, 3.0], [2.0, 1.0, 0.5], [0.0, 1.0, 4.0]]
_T = [2.0, 1.8, 1.6, 1.5, 1.3, 1.1]
_NF = list(np.arange(-8.0, 8.0))
_NP = [0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 2.0, 0.001, 0.004, 2.0, 1.0, 1.0, 1.0, 1.0, 0.0]

# (call, good value): the call takes the one array under test.
REAL: dict[str, tuple[Callable[[Any], object], object]] = {
    "gcc_phat.x": (lambda v: sf.gcc_phat(v, _S, 8.0), _S),
    "gcc_phat.y": (lambda v: sf.gcc_phat(_S, v, 8.0), _S),
    "energy_separation": (lambda v: sf.energy_separation(v, 8.0), _S),
    "decay_time": (lambda v: sf.decay_time(v, 100.0), _DB),
    "iacc.left": (lambda v: sf.iacc(v, _S, 1000.0), _S),
    "iacc.right": (lambda v: sf.iacc(_S, v, 1000.0), _S),
    "lateral_fraction.omni": (lambda v: sf.lateral_fraction(v, _S, 1000.0), _S),
    "lateral_fraction.figure_eight": (lambda v: sf.lateral_fraction(_S, v, 1000.0), _S),
    "modulation_transfer.frequencies": (
        lambda v: sf.modulation_transfer(_D, 100.0, v),
        [1.0, 2.0],
    ),
    "psd_confidence_interval": (lambda v: sf.psd_confidence_interval(v, 4.0), _P),
    "coherence_confidence_interval": (
        lambda v: sf.coherence_confidence_interval(v, 4),
        [0.1, 0.5, 0.9],
    ),
    "mfcc.power_spectrum": (lambda v: sf.mfcc(v, _W, 2), _P),
    "mfcc.filterbank": (lambda v: sf.mfcc(_P, v, 2), _W),
    "delta": (lambda v: sf.delta(v), _F),
    "analytic_signal": (lambda v: sf.analytic_signal(v), _S),
    "bass_ratio": (lambda v: sf.bass_ratio(v), _T),
    "treble_ratio": (lambda v: sf.treble_ratio(v), _T),
    "FirFilter.taps": (lambda v: sf.FirFilter(v), _P),
    "IirFilter.sos": (lambda v: sf.IirFilter(v), [[1.0, 0.5, 0.0, 1.0, -0.2, 0.0]]),
    "fir_response.frequencies": (lambda v: sf.fir_response(_P, v, 8.0), [0.0, 1.0]),
    "fir_frequency_sampling.gains": (
        lambda v: sf.fir_frequency_sampling(9, [0.0, 4.0], v, 8.0),
        [1.0, 0.0],
    ),
    "fir_least_squares.bands": (
        lambda v: sf.fir_least_squares(11, v, [1.0, 1.0, 0.0, 0.0], 8.0),
        [0.0, 1.0, 2.0, 4.0],
    ),
    "fir_least_squares.desired": (
        lambda v: sf.fir_least_squares(11, [0.0, 1.0, 2.0, 4.0], v, 8.0),
        [1.0, 1.0, 0.0, 0.0],
    ),
    "fir_equiripple.bands": (
        lambda v: sf.fir_equiripple(11, v, [1.0, 0.0], 8.0),
        [0.0, 1.0, 2.0, 4.0],
    ),
    "fir_equiripple.desired": (
        lambda v: sf.fir_equiripple(11, [0.0, 1.0, 2.0, 4.0], v, 8.0),
        [1.0, 0.0],
    ),
    "multitap_delay.gains": (lambda v: sf.multitap_delay(_S, [1, 2], v), [0.5, 0.25]),
    "schroeder_reverb.comb_gains": (
        lambda v: sf.schroeder_reverb(_S, [3], v, [2], 0.5, 0.5),
        [0.7],
    ),
    "ca_cfar_2d": (lambda v: sf.ca_cfar_2d(v, (0, 0), (1, 1), 0.5), _F),
    "spectral_flatness.frequencies": (lambda v: sf.spectral_flatness(v, _P), [0.0, 1.0, 2.0, 3.0]),
    "spectral_flatness.psd": (lambda v: sf.spectral_flatness([0.0, 1.0, 2.0, 3.0], v), _P),
    "spectral_flux.current": (
        lambda v: sf.spectral_flux([0.0, 1.0, 2.0, 3.0], _P, v),
        [2.0, 1.0, 3.0, 4.0],
    ),
    "noise_power_ratio.band": (
        lambda v: sf.noise_power_ratio(_NF, _NP, v, [-0.5, 0.5]),
        [-6.5, 6.5],
    ),
    "noise_power_ratio.notch": (
        lambda v: sf.noise_power_ratio(_NF, _NP, [-6.5, 6.5], v),
        [-0.5, 0.5],
    ),
    "acpr.offsets": (lambda v: sf.acpr(_NF, _NP, 0.0, 2.0, v), [4.0]),
    "harmonic_centroid.frequencies": (
        lambda v: sf.harmonic_centroid(v, [9.0, 4.0, 1.0], [1, 2, 3]),
        [100.0, 200.0, 300.0],
    ),
    "harmonic_centroid.heights": (
        lambda v: sf.harmonic_centroid([100.0, 200.0, 300.0], v, [1, 2, 3]),
        [9.0, 4.0, 1.0],
    ),
    "harmonic_centroid.orders": (
        lambda v: sf.harmonic_centroid([100.0, 200.0, 300.0], [9.0, 4.0, 1.0], v),
        [1.0, 2.0, 3.0],
    ),
    "window_stats": (lambda v: sf.window_stats(v), _P),
    "peak_widths.psd": (lambda v: sf.peak_widths([0.0, 1.0, 2.0, 3.0], v), [1.0, 3.0, 2.0, 1.0]),
    "exceedance_levels.powers": (
        lambda v: sf.exceedance_levels(v, [10.0, 50.0]),
        [5.0, 1.0, 4.0, 2.0, 3.0],
    ),
    "exceedance_levels.percents": (
        lambda v: sf.exceedance_levels([5.0, 1.0, 4.0, 2.0, 3.0], v),
        [10.0, 50.0, 90.0],
    ),
    "noise_figure_cascade.gains_db": (
        lambda v: sf.noise_figure_cascade([3.0, 5.0], v),
        [10.0, 20.0],
    ),
    "gain_compression.output_db": (
        lambda v: sf.gain_compression([-30.0, -25.0, -20.0, -15.0, -10.0], v),
        [-20.0, -15.0, -10.0, -5.5, -1.0],
    ),
    "power_ccdf.levels_db": (lambda v: sf.power_ccdf(_S, v), [0.0, 3.0]),
    "farrow_delay.delays": (lambda v: sf.farrow_delay(_S[:4], v), [0.0, 0.5, 1.0, 0.25]),
    "color_noise": (lambda v: sf.color_noise(v, 1.0), _S),
    "pwm": (lambda v: sf.pwm(v, 8.0, 1.0), [0.25, 0.5, 0.75]),
    "polyblep_pwm": (lambda v: sf.polyblep_pwm(v, 8.0, 1.0), [0.25, 0.5, 0.75]),
    "multitone": (lambda v: sf.multitone(8.0, 4, v), [1.0, 2.0]),
    "wavetable": (lambda v: sf.wavetable(v, 8.0, 4, 1.0), [0.0, 1.0, 0.0, -1.0]),
}
# Arrays checked as samples, real or complex, then refused when complex ("must be real").
SAMPLED: dict[str, tuple[Callable[[Any], object], object]] = {
    "ca_cfar": (lambda v: sf.ca_cfar(v, 0, 1, 0.5), _P),
    "saturate": (lambda v: sf.saturate(v, 2.0), _S),
    "hodrick_prescott": (lambda v: sf.hodrick_prescott(v, 1600.0), _S),
}
# Arrays that may also be complex.
COMPLEX: dict[str, tuple[Callable[[Any], object], object]] = {
    "Signal": (lambda v: sf.Signal(v, 1.0), _S),
    "iq_imbalance": (lambda v: sf.iq_imbalance(v, 1.0, 0.1), _S),
    "convolve.x": (lambda v: sf.convolve(v, _P), _S),
    "convolve.h": (lambda v: sf.convolve(_S, v), _P),
    "FirFilter.process": (lambda v: sf.FirFilter(_P).process(v), _S),
    "IirFilter.process": (
        lambda v: sf.IirFilter([[1.0, 0.5, 0.0, 1.0, -0.2, 0.0]]).process(v),
        _S,
    ),
    "Resampler.process": (lambda v: sf.Resampler(2, 1).process(v), _S),
    "fft": (lambda v: sf.fft(v), _S),
    "coherence.x": (lambda v: sf.coherence(v, _S, 8.0, nperseg=16), _S),
    "coherence.y": (lambda v: sf.coherence(_S, v, 8.0, nperseg=16), _S),
    "teager_energy": (lambda v: sf.teager_energy(v), _S),
    "clarity": (lambda v: sf.clarity(v, 1000.0), _S),
    "sound_strength.reference": (lambda v: sf.sound_strength(_S, v), _S),
    "power_ccdf.samples": (lambda v: sf.power_ccdf(v, [0.0, 3.0]), _S),
    "time_weighting": (lambda v: sf.time_weighting(v, 1000.0, 0.01), _S),
    "farrow_delay.samples": (lambda v: sf.farrow_delay(v, [0.5] * 4), _S[:4]),
    "farrow_resample": (lambda v: sf.farrow_resample(v, 1.5), _S),
    "saleh_amplifier": (lambda v: sf.saleh_amplifier(v, 2.0, 1.0, 1.0, 1.0), _S),
    "rapp_amplifier": (lambda v: sf.rapp_amplifier(v, 1.0, 1.0, 2.0), _S),
    "ghorbani_amplifier": (
        lambda v: sf.ghorbani_amplifier(v, 8.0, 1.5, 6.5, -0.07, 4.0, 2.0, 5.0, -0.003),
        _S,
    ),
    "memory_polynomial.samples": (lambda v: sf.memory_polynomial(v, [[1.0, 0.1]]), _S),
    "memory_polynomial.coefficients": (
        lambda v: sf.memory_polynomial(_S, v),
        [[1.0, 0.1], [0.0, 0.02]],
    ),
    "frequency_offset": (lambda v: sf.frequency_offset(v, 1.0, 8.0), _S),
    "dc_offset": (lambda v: sf.dc_offset(v, 0.1), _S),
    "phase_noise": (lambda v: sf.phase_noise(v, 1.0, 8.0, seed=1), _S),
    "multipath.samples": (lambda v: sf.multipath(v, [0, 2], [1.0, 0.5]), _S),
    "multipath.gains": (lambda v: sf.multipath(_S, [0, 2], v), [1.0, 0.5]),
    "rician_fading": (lambda v: sf.rician_fading(v, 3.0, 4, seed=1), _S),
    "clock_drift": (lambda v: sf.clock_drift(v, 10.0, 20.0), _S),
    "clock_jitter": (lambda v: sf.clock_jitter(v, 0.01, seed=1), _S),
    "clock_offset": (lambda v: sf.clock_offset(v, 10.0), _S),
    "fractional_delay": (lambda v: sf.fractional_delay(v, 0.5), _S),
    "qpsk_carrier_tracking": (lambda v: sf.qpsk_carrier_tracking(v, 0.1, 0.01), _S),
    "psk8_carrier_tracking": (lambda v: sf.psk8_carrier_tracking(v, 0.1, 0.01), _S),
    "qam16_carrier_tracking": (lambda v: sf.qam16_carrier_tracking(v, 0.1, 0.01), _S),
    "qam64_carrier_tracking": (lambda v: sf.qam64_carrier_tracking(v, 0.1, 0.01), _S),
    "qam256_carrier_tracking": (lambda v: sf.qam256_carrier_tracking(v, 0.1, 0.01), _S),
    "cma_equalizer": (lambda v: sf.cma_equalizer(v, 3, 0.01), _S),
    "cma_equalizer.initial_taps": (
        lambda v: sf.cma_equalizer(_S, 3, 0.01, initial_taps=v),
        [0.0, 1.0, 0.0],
    ),
    "dfe_equalizer.samples": (
        lambda v: sf.dfe_equalizer(v, _S[:8], 3, 1, 0.01, decision="qpsk"),
        _S,
    ),
    "dfe_equalizer.training": (
        lambda v: sf.dfe_equalizer(_S, v, 3, 1, 0.01, decision="qpsk"),
        _S[:8],
    ),
    "dfe_least_squares.samples": (lambda v: sf.dfe_least_squares(v, _D, 3, 1), _S),
    "dfe_least_squares.training": (lambda v: sf.dfe_least_squares(_S, v, 3, 1), _D),
    "lms_equalizer.samples": (lambda v: sf.lms_equalizer(v, _S[:8], 3, 0.01), _S),
    "lms_equalizer.training": (lambda v: sf.lms_equalizer(_S, v, 3, 0.01), _S[:8]),
    "rls_equalizer": (lambda v: sf.rls_equalizer(v, _S[:8], 3, 0.99), _S),
    "timing_offset": (lambda v: sf.timing_offset(v, 4), _S),
    "qpsk_frequency_offset": (lambda v: sf.qpsk_frequency_offset(v, 1000.0), _S),
    "qpsk_phase_offset": (lambda v: sf.qpsk_phase_offset(v), _S),
    "power_frequency_offset": (lambda v: sf.power_frequency_offset(v, 1000.0, 4), _S),
    "qpsk_block_phases": (lambda v: sf.qpsk_block_phases(v, 8), _S),
    "psk8_phase_offset": (lambda v: sf.psk8_phase_offset(v), _S),
    "psk8_block_phases": (lambda v: sf.psk8_block_phases(v, 8), _S),
    "gardner_timing": (lambda v: sf.gardner_timing(v, 4, 0.01, 0.001), _S),
    "qpsk_demap_hard": (lambda v: sf.qpsk_demap_hard(v), _S),
    "qpsk_demap_llr": (lambda v: sf.qpsk_demap_llr(v, 0.1), _S),
    "psk8_demap_hard": (lambda v: sf.psk8_demap_hard(v), _S),
    "psk8_demap_llr": (lambda v: sf.psk8_demap_llr(v, 0.1), _S),
    "qam16_demap_hard": (lambda v: sf.qam16_demap_hard(v), _S),
    "qam16_demap_llr": (lambda v: sf.qam16_demap_llr(v, 0.1), _S),
    "qam64_demap_hard": (lambda v: sf.qam64_demap_hard(v), _S),
    "qam64_demap_llr": (lambda v: sf.qam64_demap_llr(v, 0.1), _S),
    "fsk_demod_noncoherent": (lambda v: sf.fsk_demod_noncoherent(v, 2, 8, 1.0), _S),
    "evm.measured": (lambda v: sf.evm(v, _S), _S),
    "evm.reference": (lambda v: sf.evm(_S, v), _S),
    "kay_frequency": (lambda v: sf.kay_frequency(v, 1000.0), _S),
    "am_am_pm.input": (lambda v: sf.am_am_pm(v, _S, [-40.0, 0.0, 10.0]), _S),
    "am_am_pm.output": (lambda v: sf.am_am_pm(_S, v, [-40.0, 0.0, 10.0]), _S),
}


def _bad(good: object, complex_ok: bool) -> dict[str, object]:
    g = np.asarray(good, dtype=np.float64)
    huge = g.astype(object)
    huge.flat[0] = 10**400
    obool = g.astype(object)
    obool.flat[0] = True
    ostr = g.astype(object)
    ostr.flat[0] = "1"
    out: dict[str, object] = {
        "strings": g.astype(str),
        "bytes": g.astype("S"),
        "bools": np.ones(g.shape, dtype=bool),
        "datetime": g.astype(np.int64).astype("datetime64[s]"),
        "timedelta": g.astype(np.int64).astype("timedelta64[s]"),
        "huge_int": huge,
        "object_bool": obool,
        "object_string": ostr,
    }
    if not complex_ok:
        ocx = g.astype(object)
        ocx.flat[0] = 1j
        out["object_complex"] = ocx
    return out


_ALL = {**REAL, **COMPLEX, **SAMPLED}
CASES = [(k, b) for k in sorted(_ALL) for b in sorted(_bad(_ALL[k][1], k not in REAL))]


@pytest.mark.parametrize(("name", "bad"), CASES)
def test_rejects_non_numbers(name: str, bad: str) -> None:
    call, good = _ALL[name]
    with pytest.raises(ValueError, match="numbers"):
        call(_bad(good, name not in REAL)[bad])


@pytest.mark.parametrize("name", sorted(_ALL))
def test_accepts_numbers(name: str) -> None:
    call, good = _ALL[name]
    g = np.asarray(good, dtype=np.float64)
    for v in (good, g.astype(np.float32), g.astype(object)):
        call(v)


def test_signal_keeps_its_dtype() -> None:
    assert sf.Signal(np.ones(3, np.float32), 1.0).samples.dtype == np.float32
    assert sf.Signal(np.ones(3, np.complex64), 1.0).samples.dtype == np.complex64
    assert sf.Signal(np.array([1, 2]), 1.0).samples.dtype == np.float64


def test_sample_values() -> None:
    a = sample_values(np.array([1, 2.5j, 2**70], dtype=object), "x")
    assert a.dtype == np.complex128
    assert a.tolist() == [1, 2.5j, float(2**70)]
    b = sample_values(np.array([1, 2.5], dtype=object), "x")
    assert b.dtype == np.float64 and b.tolist() == [1.0, 2.5]
    c = np.ones(2, np.complex64)
    assert sample_values(c, "x") is c
    assert sample_values(np.array([1, 2]), "x").dtype == np.float64
