"""qpsk_link checks each field in full, in the order the config declares them, before the
rules across fields, and every error names its field (ADR 1006). The C# tests use the same
tables (LinkCheckOrderTests.cs)."""

from __future__ import annotations

import math
from typing import Any

import pytest

from signalforge.link import QpskLinkConfig, qpsk_link

# one bad value for each field, in the order qpsk_link checks them
BAD: list[tuple[str, dict[str, Any]]] = [
    ("num_symbols", {"num_symbols": 1}),
    ("eb_n0_db", {"eb_n0_db": math.nan}),
    ("symbol_rate", {"symbol_rate": 0.0}),
    ("samples_per_symbol", {"samples_per_symbol": 1}),
    ("rolloff", {"rolloff": 1.5}),
    ("span_symbols", {"span_symbols": 3}),
    ("delay_samples", {"delay_samples": -1}),
    ("frequency_offset_hz", {"frequency_offset_hz": math.nan}),
    ("phase", {"phase": math.inf}),
    ("preamble_symbols", {"preamble_symbols": 0}),
    ("phase_block_symbols", {"phase_block_symbols": 0}),
    ("prbs_order", {"prbs_order": 8}),
    ("seed", {"seed": -1}),
    ("modulation", {"modulation": "bpsk"}),
    ("phase_noise_linewidth_hz", {"phase_noise_linewidth_hz": -1.0}),
    ("clock_offset_ppm", {"clock_offset_ppm": 2e5}),
    ("timing_loop_gains", {"timing_loop_gains": (-1.0, 0.0)}),
    ("carrier_loop_gains", {"carrier_loop_gains": (0.0, -1.0)}),
    ("ofdm_nfft", {"ofdm_nfft": 1}),
    ("ofdm_cp_len", {"ofdm_cp_len": 0}),
    ("ofdm_subcarriers", {"ofdm_subcarriers": (1, 1)}),
    ("multipath_delays", {"multipath_delays": (-1,)}),
    ("multipath_gains", {"multipath_gains": ((math.nan, 0.0),)}),
    ("equalizer_taps", {"equalizer_taps": 0}),
    ("equalizer_step", {"equalizer_step": 3.0}),
    ("equalizer_feedback", {"equalizer_feedback": -1}),
    ("equalizer_start", {"equalizer_start": "zero"}),
    ("equalizer_loop_gains", {"equalizer_loop_gains": (-1.0, 0.0)}),
    ("pilot_interval", {"pilot_interval": 0}),
    ("equalizer_forgetting", {"equalizer_forgetting": 0.0}),
]

# configs that pass every field check but break a rule across fields, or one the run finds
ACROSS: list[dict[str, Any]] = [
    {"equalizer_feedback": 1},
    {"equalizer_start": "least_squares"},
    {"equalizer_loop_gains": (0.1, 0.0)},
    {"pilot_interval": 4},
    {"equalizer_forgetting": 0.99},
    {"equalizer_taps": 3, "equalizer_start": "least_squares", "preamble_symbols": 2},
    {"equalizer_taps": 3, "modulation": "fsk2"},
    {"equalizer_taps": 3, "samples_per_symbol": 5},
    {"equalizer_taps": 3, "preamble_symbols": 64},
    {"equalizer_taps": 3, "timing_loop_gains": (0.1, 0.0)},
    {"multipath_delays": (0,), "multipath_gains": ((1.0, 0.0),)},
    {"multipath_delays": (0, 1), "multipath_gains": ((1.0, 0.0),)},
    {"modulation": "fsk4", "samples_per_symbol": 2},
    {"modulation": "fsk2", "timing_loop_gains": (0.1, 0.0)},
    {"modulation": "fsk2", "carrier_loop_gains": (0.1, 0.0)},
    {"modulation": "ofdm"},
    {"symbol_rate": 1e308},
    {"symbol_rate": 1e-308, "phase_noise_linewidth_hz": 1e300},
    {"num_symbols": 1000, "clock_offset_ppm": 1e5},
    {"eb_n0_db": -1e308},
]

# what each modulation's chain needs besides the defaults
CHAINS: list[dict[str, Any]] = [
    {},
    {"modulation": "fsk2"},
    {"modulation": "ofdm", "ofdm_nfft": 8, "ofdm_cp_len": 2, "ofdm_subcarriers": (1, 2)},
]


def _error(fields: dict[str, Any]) -> str:
    with pytest.raises(ValueError) as e:
        qpsk_link(QpskLinkConfig(**{"num_symbols": 64, **fields}))
    return str(e.value)


@pytest.mark.parametrize(("name", "fields"), BAD, ids=[b[0] for b in BAD])
def test_each_bad_field_is_named(name: str, fields: dict[str, Any]) -> None:
    assert _error(fields).startswith(f"{name} ")


@pytest.mark.parametrize(
    ("i", "j"), [(i, j) for i in range(len(BAD)) for j in range(i + 1, len(BAD))]
)
def test_the_first_bad_field_is_named(i: int, j: int) -> None:
    (name, first), (_, second) = BAD[i], BAD[j]
    assert _error({**second, **first}).startswith(f"{name} ")


@pytest.mark.parametrize("k", range(len(ACROSS)))
def test_every_field_is_checked_before_the_rules_across_fields(k: int) -> None:
    rule = ACROSS[k]
    _error(rule)  # breaks a rule on its own
    for name, fields in BAD:
        if not fields.keys() & rule.keys():
            assert _error({**rule, **fields}).startswith(f"{name} "), (name, rule)


@pytest.mark.parametrize(
    ("delays", "gains"), [((0, 1), ((1.0, 0.0),)), ((0,), None), (None, ((1.0, 0.0),))]
)
def test_unpaired_multipath_lists_are_named(delays: Any, gains: Any) -> None:
    fields = {"equalizer_taps": 3, "multipath_delays": delays, "multipath_gains": gains}
    assert _error(fields) == (
        "multipath_delays and multipath_gains must both be None or lists of equal length"
    )


def test_a_pilot_at_every_symbol_is_named() -> None:
    # every data symbol a pilot would leave none to compare (ADR 1008)
    pilots: dict[str, Any] = {"equalizer_taps": 3, "equalizer_loop_gains": (0.1, 0.0)}
    assert _error({**pilots, "pilot_interval": 1}) == "pilot_interval must be at least 2"
    r = qpsk_link(QpskLinkConfig(num_symbols=64, **pilots, pilot_interval=2))
    assert r.bit_errors.compared == 2 * (32 - 16)  # 32 data symbols after the preamble, 16 pilots


@pytest.mark.parametrize("chain", CHAINS, ids=["qpsk", "fsk2", "ofdm"])
@pytest.mark.parametrize(
    ("fields", "name"),
    [
        ({"symbol_rate": 1e308}, "symbol_rate"),
        ({"symbol_rate": 1e-308, "phase_noise_linewidth_hz": 1e300}, "phase_noise_linewidth_hz"),
        ({"eb_n0_db": -1e308}, "eb_n0_db"),
    ],
)
def test_what_the_channel_cannot_hold_is_named(
    chain: dict[str, Any], fields: dict[str, Any], name: str
) -> None:
    assert _error({**chain, **fields}).startswith(f"{name} ")


@pytest.mark.parametrize(
    ("fields", "name"),
    [
        ({"timing_loop_gains": 0.1}, "timing_loop_gains"),
        ({"carrier_loop_gains": (0.1,)}, "carrier_loop_gains"),
        ({"equalizer_taps": 3, "equalizer_loop_gains": 0.1}, "equalizer_loop_gains"),
        ({"multipath_delays": 3, "multipath_gains": ((1.0, 0.0),)}, "multipath_delays"),
        ({"multipath_delays": (0,), "multipath_gains": (0.5,)}, "multipath_gains"),
        ({"multipath_delays": (0,), "multipath_gains": 0.5}, "multipath_gains"),
        ({"multipath_delays": (), "multipath_gains": ()}, "multipath_delays"),
        ({"multipath_delays": (0,), "multipath_gains": ()}, "multipath_gains"),
        ({"modulation": "ofdm", "ofdm_subcarriers": ()}, "ofdm_subcarriers"),
        ({"modulation": "ofdm", "ofdm_subcarriers": 5}, "ofdm_subcarriers"),
        ({"modulation": "ofdm", "ofdm_subcarriers": (1.0,)}, "ofdm_subcarriers"),
        ({"modulation": "ofdm", "ofdm_subcarriers": (True,)}, "ofdm_subcarriers"),
    ],
)
def test_a_scalar_where_a_list_goes_is_a_value_error(fields: dict[str, Any], name: str) -> None:
    assert _error(fields).startswith(f"{name} ")
