"""256-QAM in the link (conventions: QPSK link; ADR 0789)."""

from __future__ import annotations

import dataclasses
import math
from typing import Any

import pytest

import signalforge as sf
from signalforge.link import QpskLinkConfig, qpsk_link

# an echo of 0.7 one symbol late (test_link_dfe's 0.9 is too strong for the impulse start here)
ECHO = {"multipath_delays": (0, 4), "multipath_gains": ((1.0, 0.0), (0.7, 0.0))}


@pytest.mark.parametrize(
    ("df", "phase", "delay"), [(25.0, -2.2, 5), (-30.0, 0.7, 2), (0.0, 0.0, 0)]
)
def test_noiseless_has_no_errors(df: float, phase: float, delay: int) -> None:
    # 2000 symbols: the fourth powers' self-noise must average out before 256-QAM's outer
    # points, 0.047 rad from their edges, decide right
    r = qpsk_link(
        QpskLinkConfig(
            num_symbols=2000, modulation="qam256", frequency_offset_hz=df, phase=phase,
            delay_samples=delay,
        )
    )  # fmt: skip
    assert r.bit_errors.compared == 16000
    assert r.bit_errors.errors == 0
    assert r.evm is not None and r.evm.rms < 0.025


def test_a_short_frame_needs_the_carrier_loop() -> None:
    # over 400 symbols the blind block phases leave a frequency error that turns the outer points
    # past their edges; the decision-directed loop takes it out
    cfg = QpskLinkConfig(
        num_symbols=400, modulation="qam256", frequency_offset_hz=25.0, phase=-2.2, delay_samples=5
    )
    assert qpsk_link(cfg).bit_errors.errors > 20
    gains = sf.pi_loop_gains(0.01, 1 / math.sqrt(2), 1.0)
    r = qpsk_link(dataclasses.replace(cfg, carrier_loop_gains=gains))
    assert r.bit_errors.errors == 0


def test_coarse_frequency_range_is_rs_over_8() -> None:
    # the fourth power aliases beyond Rs/8 = 125 Hz at 1000 Bd: 140 Hz reads as 140 - 250; well
    # inside it, 60 Hz is clean (the offset before the matched filter costs 256-QAM from 80 Hz)
    cfg = QpskLinkConfig(num_symbols=2000, modulation="qam256", frequency_offset_hz=140.0)
    assert qpsk_link(cfg).bit_errors.rate > 0.1
    assert qpsk_link(dataclasses.replace(cfg, frequency_offset_hz=60.0)).bit_errors.errors == 0
    # 70 Hz is past Rs/16, where an eighth power would alias, but inside the fourth power's range
    assert qpsk_link(dataclasses.replace(cfg, frequency_offset_hz=70.0)).bit_errors.rate < 0.001


def test_ber_near_theory() -> None:
    cfg = QpskLinkConfig(
        num_symbols=20000, eb_n0_db=19.0, modulation="qam256", frequency_offset_hz=-12.0,
        phase=0.6, delay_samples=3, preamble_symbols=64, seed=8,
    )  # fmt: skip
    r = qpsk_link(cfg)
    assert r.ber_theory == sf.qam256_ber_theory(19.0)
    expected = r.ber_theory * r.bit_errors.compared  # about 234
    assert 0.8 * expected < r.bit_errors.errors < 1.4 * expected
    assert r.frequency_offset_hz is not None
    assert abs(r.frequency_offset_hz + 12.0) < 0.05


def test_carrier_loop() -> None:
    gains = sf.pi_loop_gains(0.002, 1 / math.sqrt(2), 1.0)
    r = qpsk_link(
        QpskLinkConfig(
            num_symbols=4000, eb_n0_db=26.0, modulation="qam256", frequency_offset_hz=-12.0,
            phase=1.0, carrier_loop_gains=gains, seed=2,
        )
    )  # fmt: skip
    assert r.bit_errors.errors <= 3


def test_the_loop_decides_256_qam() -> None:
    # without noise the right decisions leave the loop only the pulse's own small ISI (EVM 0.0073);
    # a 64-QAM decision would jitter the phase (0.0125)
    gains = sf.pi_loop_gains(0.01, 1 / math.sqrt(2), 1.0)
    r = qpsk_link(
        QpskLinkConfig(
            num_symbols=4000, modulation="qam256", frequency_offset_hz=-12.0, phase=1.0,
            carrier_loop_gains=gains,
        )
    )  # fmt: skip
    assert r.bit_errors.errors == 0
    assert r.evm is not None and r.evm.rms < 0.009


def test_the_preamble_resolves_the_pi_over_2_ambiguity() -> None:
    # every phase a multiple of pi/2 apart gives the same block phases; the preamble picks one
    for k in range(-4, 5):
        r = qpsk_link(
            QpskLinkConfig(num_symbols=2000, modulation="qam256", phase=0.05 + k * math.pi / 2)
        )
        assert r.bit_errors.errors == 0


def _dfe(**kw: Any) -> QpskLinkConfig:
    base: dict[str, Any] = {
        "num_symbols": 4000,
        "preamble_symbols": 1000,
        "delay_samples": 3,
        "frequency_offset_hz": 5.0,
        "phase": 0.7,
        "modulation": "qam256",
        "equalizer_taps": 11,
        "equalizer_feedback": 2,
        **ECHO,
    }
    return QpskLinkConfig(**{**base, **kw})


def test_noiseless_echo_is_recovered_with_feedback() -> None:
    r = qpsk_link(_dfe())
    assert r.bit_errors.errors == 0
    assert r.evm is not None and r.evm.rms < 0.025


def test_the_linear_equalizer_cannot_span_the_echo() -> None:
    assert qpsk_link(_dfe(equalizer_feedback=0)).bit_errors.errors > 0


def test_depends_only_on_offset_over_rate() -> None:
    # as test_qpsk_link's test for the other modulations: rate and offset times 2^-1062
    s = 2.0**-1062
    cfg = QpskLinkConfig(
        num_symbols=1024, delay_samples=37, frequency_offset_hz=0.25, phase=1.1,
        modulation="qam256",
    )  # fmt: skip
    base = qpsk_link(cfg)
    r = qpsk_link(
        dataclasses.replace(cfg, frequency_offset_hz=0.25 * s, symbol_rate=cfg.symbol_rate * s)
    )
    assert base.frequency_offset_hz is not None and r.frequency_offset_hz is not None
    assert base.phase_offset is not None and r.phase_offset is not None
    assert r.frequency_offset_hz == base.frequency_offset_hz * s
    assert abs(r.phase_offset - base.phase_offset) < 1e-12
    assert r.bit_errors == base.bit_errors


def test_bad_modulation_names() -> None:
    for bad in ("qam128", "QAM256", "256qam"):
        with pytest.raises(ValueError, match="modulation"):
            qpsk_link(QpskLinkConfig(num_symbols=100, modulation=bad))
