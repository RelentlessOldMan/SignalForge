"""8- and 16-FSK in the link (conventions: QPSK link, FSK; ADR 0790)."""

from __future__ import annotations

import pytest

from signalforge import QpskLinkConfig, fsk_ber_theory, qpsk_link


@pytest.mark.parametrize(("modulation", "m"), [("fsk8", 8), ("fsk16", 16)])
@pytest.mark.parametrize(("extra", "delay"), [(0, 0), (0, 7), (3, 11), (None, 37)])
def test_noiseless_finds_the_delay(modulation: str, m: int, extra: int | None, delay: int) -> None:
    sps = 2 * m if extra is None else m + extra
    r = qpsk_link(
        QpskLinkConfig(300, modulation=modulation, samples_per_symbol=sps, delay_samples=delay)
    )
    assert r.timing_offset == delay % sps
    assert r.frame_start == delay // sps
    assert r.bit_errors.errors == 0
    assert r.bit_errors.compared == 300 * (m.bit_length() - 1)
    assert r.ber_theory is None


@pytest.mark.parametrize("modulation", ["fsk8", "fsk16"])
@pytest.mark.parametrize(
    ("df", "phase", "ppm"), [(20.0, 1.0, 0.0), (-35.0, -2.5, 0.0), (0.0, 0.0, 60.0), (10, 3, -60)]
)
def test_noiseless_with_offsets_has_no_errors(
    modulation: str, df: float, phase: float, ppm: float
) -> None:
    r = qpsk_link(
        QpskLinkConfig(
            500, modulation=modulation, samples_per_symbol=16, frequency_offset_hz=df, phase=phase,
            clock_offset_ppm=ppm, delay_samples=6,
        )
    )  # fmt: skip
    assert r.bit_errors.errors == 0
    assert r.frame_start * 16 + r.timing_offset in (6, 7)


@pytest.mark.parametrize(("modulation", "m", "eb"), [("fsk8", 8, 5.0), ("fsk16", 16, 4.0)])
def test_ber_near_theory(modulation: str, m: int, eb: float) -> None:
    r = qpsk_link(
        QpskLinkConfig(
            20000, eb_n0_db=eb, modulation=modulation, samples_per_symbol=m, delay_samples=3,
            frequency_offset_hz=8, seed=5,
        )
    )  # fmt: skip
    assert r.ber_theory == fsk_ber_theory(eb, m)
    expected = r.ber_theory * r.bit_errors.compared  # 8-FSK about 773, 16-FSK about 1300
    assert 0.8 * expected < r.bit_errors.errors < 1.2 * expected
    assert r.frame_start * m + r.timing_offset in (3, 4)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"modulation": "fsk8", "samples_per_symbol": 7},
        {"modulation": "fsk16", "samples_per_symbol": 15},
        {"modulation": "fsk16", "samples_per_symbol": 16, "carrier_loop_gains": [0.05, 0.001]},
        {"modulation": "fsk8", "samples_per_symbol": 8, "equalizer_taps": 3},
        {"modulation": "fsk32", "samples_per_symbol": 32},
        {"modulation": "FSK8", "samples_per_symbol": 8},
    ],
)
def test_rejects(kwargs: dict[str, object]) -> None:
    with pytest.raises(ValueError):
        qpsk_link(QpskLinkConfig(64, **kwargs))  # type: ignore[arg-type]


def test_unknown_modulation_lists_the_new_orders() -> None:
    with pytest.raises(ValueError, match=r"fsk16.*fsk8"):
        qpsk_link(QpskLinkConfig(64, modulation="bpsk"))
