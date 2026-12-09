"""16-PSK in the link (conventions: QPSK link; ADR 0786)."""

from __future__ import annotations

import dataclasses
import math
from typing import Any

import pytest

import signalforge as sf
from signalforge.link import QpskLinkConfig, qpsk_link

# an echo of 0.9 one symbol late, as in test_link_dfe
ECHO = {"multipath_delays": (0, 4), "multipath_gains": ((1.0, 0.0), (0.9, 0.0))}


@pytest.mark.parametrize(
    ("df", "phase", "delay"), [(25.0, -2.2, 5), (-30.0, 0.7, 2), (0.0, 0.0, 0)]
)
def test_noiseless_has_no_errors(df: float, phase: float, delay: int) -> None:
    r = qpsk_link(
        QpskLinkConfig(
            num_symbols=400, modulation="psk16", frequency_offset_hz=df, phase=phase,
            delay_samples=delay,
        )
    )  # fmt: skip
    assert r.bit_errors.compared == 1600
    assert r.bit_errors.errors == 0
    assert r.evm is not None and r.evm.rms < 0.01


def test_coarse_frequency_range_is_rs_over_32() -> None:
    # the sixteenth power aliases beyond Rs/32 = 31.25 Hz at 1000 Bd: 40 Hz reads as 40 - 62.5
    cfg = QpskLinkConfig(num_symbols=400, modulation="psk16", frequency_offset_hz=40.0)
    r = qpsk_link(cfg)
    assert r.bit_errors.rate > 0.1
    assert qpsk_link(dataclasses.replace(cfg, modulation="psk8")).bit_errors.errors == 0


def test_ber_near_theory() -> None:
    cfg = QpskLinkConfig(
        num_symbols=20000, eb_n0_db=14.0, modulation="psk16", frequency_offset_hz=-12.0,
        phase=0.6, delay_samples=3, preamble_symbols=64, seed=8,
    )  # fmt: skip
    r = qpsk_link(cfg)
    assert r.ber_theory == sf.psk16_ber_theory(14.0)
    expected = r.ber_theory * r.bit_errors.compared  # about 114
    assert 0.7 * expected < r.bit_errors.errors < 1.4 * expected
    assert r.frequency_offset_hz is not None
    assert abs(r.frequency_offset_hz + 12.0) < 0.05


def test_carrier_loop() -> None:
    gains = sf.pi_loop_gains(0.005, 1 / math.sqrt(2), 1.0)
    r = qpsk_link(
        QpskLinkConfig(
            num_symbols=4000, eb_n0_db=20.0, modulation="psk16", frequency_offset_hz=-12.0,
            phase=1.0, carrier_loop_gains=gains, seed=2,
        )
    )  # fmt: skip
    assert r.bit_errors.errors <= 3


def test_the_preamble_resolves_the_pi_over_8_ambiguity() -> None:
    # every phase a multiple of pi/8 apart gives the same block phases; the preamble picks one
    for k in range(-8, 9, 3):
        r = qpsk_link(
            QpskLinkConfig(num_symbols=300, modulation="psk16", phase=0.05 + k * math.pi / 8)
        )
        assert r.bit_errors.errors == 0


def _dfe(**kw: Any) -> QpskLinkConfig:
    base: dict[str, Any] = {
        "num_symbols": 4000,
        "preamble_symbols": 1000,
        "delay_samples": 3,
        "frequency_offset_hz": 5.0,
        "phase": 0.7,
        "modulation": "psk16",
        "equalizer_taps": 11,
        "equalizer_feedback": 2,
        **ECHO,
    }
    return QpskLinkConfig(**{**base, **kw})


def test_noiseless_echo_is_recovered_with_feedback() -> None:
    r = qpsk_link(_dfe())
    assert r.bit_errors.errors == 0
    assert r.evm is not None and r.evm.rms < 0.08


def test_the_linear_equalizer_cannot_span_the_echo() -> None:
    assert qpsk_link(_dfe(equalizer_feedback=0)).bit_errors.errors > 0


def test_depends_only_on_offset_over_rate() -> None:
    # as test_qpsk_link's test for the other modulations: rate and offset times 2^-1062
    s = 2.0**-1062
    cfg = QpskLinkConfig(
        num_symbols=1024, delay_samples=37, frequency_offset_hz=0.25, phase=1.1,
        modulation="psk16",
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
    for bad in ("psk32", "PSK16", "16psk"):
        with pytest.raises(ValueError, match="modulation"):
            qpsk_link(QpskLinkConfig(num_symbols=100, modulation=bad))
