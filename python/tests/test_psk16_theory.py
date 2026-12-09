"""16-PSK error-rate theory: limits, order, the nearest-neighbour approximation at high SNR, and
Monte-Carlo runs through psk16_map, AWGN and psk16_demap_hard (conventions: EVM and BER;
ADR 0783)."""

from __future__ import annotations

import itertools
import math
from collections.abc import Callable

import numpy as np
import pytest

import signalforge as sf


@pytest.mark.parametrize(
    ("theory", "guess"), [(sf.psk16_ber_theory, 0.5), (sf.psk16_ser_theory, 15 / 16)]
)
def test_limits(theory: Callable[[float], float], guess: float) -> None:
    assert theory(-math.inf) == pytest.approx(guess, abs=1e-15)
    assert theory(math.inf) == 0.0
    assert theory(5000.0) == 0.0
    values = [theory(db) for db in np.arange(-10.0, 24.0, 0.5)]
    assert all(a > b for a, b in itertools.pairwise(values))
    with pytest.raises(ValueError):
        theory(math.nan)


def test_bounds_and_order() -> None:
    for db in np.arange(-10.0, 24.0, 2.0):
        ps, pb = sf.psk16_ser_theory(db), sf.psk16_ber_theory(db)
        # one to four wrong bits in each wrong symbol
        assert ps / 4 <= pb <= ps
        # denser than 8-PSK at the same Eb/N0
        assert ps > sf.psk8_ser_theory(db)
        assert pb > sf.psk8_ber_theory(db)


def test_high_snr_approximation() -> None:
    for db in (16.0, 20.0):
        es_n0 = 4 * 10 ** (db / 10)
        near = math.erfc(math.sqrt(es_n0) * math.sin(math.pi / 16))
        assert sf.psk16_ser_theory(db) == pytest.approx(near, rel=1e-3, abs=0)
        assert sf.psk16_ber_theory(db) == pytest.approx(near / 4, rel=1e-3, abs=0)


@pytest.mark.parametrize(
    ("eb_n0_db", "symbols", "rel"), [(2.0, 50_000, 0.03), (12.0, 150_000, 0.06)]
)
def test_monte_carlo(eb_n0_db: float, symbols: int, rel: float) -> None:
    bits = sf.prbs(23, 4 * symbols)
    rx = sf.awgn(sf.psk16_map(bits), eb_n0_db + 10 * math.log10(4), seed=12, signal_power=1.0)
    wrong = np.asarray(sf.psk16_demap_hard(rx)) != bits
    # at 2 dB about 26000 bit errors, the second sector a tenth of them; at 12 dB about 4200
    assert wrong.mean() == pytest.approx(sf.psk16_ber_theory(eb_n0_db), rel=rel, abs=0)
    symbol_errors = wrong.reshape(-1, 4).any(axis=1).mean()
    assert symbol_errors == pytest.approx(sf.psk16_ser_theory(eb_n0_db), rel=rel, abs=0)
