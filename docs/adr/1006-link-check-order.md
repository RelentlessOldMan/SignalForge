# ADR 1006: The link checks its config field by field

Status: accepted, 2026-12-27. It applies ADRs 0834, 0838 and 0990 to the link.

## Context

ADR 0834 says both languages check arguments in the same order. ADR 0990 says each scalar is
checked in full before the next. ADR 0838 says the C# `ParamName` is a parameter of the public
method. `qpsk_link` takes one argument, its config, so those rules come down to the order of
the config's fields and to naming the field in the message.

A deep review of the link module found that neither held:

- Each language checked the fields in its own order. With two bad fields, the error could name
  a different one in each language. Examples: `num_symbols` and `span_symbols`; a NaN
  frequency and a bad modulation; `equalizer_taps = 0` or `equalizer_step = 3` and a bad
  `equalizer_start`; for FSK, `rolloff` and `timing_loop_gains`; `ofdm_nfft` and
  `ofdm_cp_len`; `ofdm_cp_len` and `ofdm_subcarriers`.
- `rolloff`, `span_symbols` and `prbs_order` were checked only when the run called
  `rrc_taps` and `prbs`. Their errors came from the helpers:
  - Python said "beta must be in [0, 1]" and "unsupported PRBS order".
  - C# named the helper's parameters `beta`, `spanSymbols` and `order`.
- Several C# messages did not name a field, for example "numbers must be finite" and the
  generic `ThrowIfLessThan` text.
- Python raised `TypeError` for a number where a list goes: a scalar `timing_loop_gains`, a
  scalar gain in `multipath_gains`, or scalar `ofdm_subcarriers` or `multipath_delays`.

## Decision

Both languages check the config in three phases:

1. **Each field in full** (its type, then its range), in the order the config declares them.
   - `rolloff` must be in `[0, 1]`, `span_symbols` even and at least 2, and `prbs_order` one of
     the `prbs` orders.
   - `multipath_delays` and `multipath_gains` are each checked on their own: a non-empty list
     when not none, the delays first.
2. **The rules across fields**, in this order:
   - the multipath lists pair up;
   - the `equalizer_*` and `pilot_interval` rules, in their existing order;
   - the equalizer's needs;
   - multipath's need for OFDM or the equalizer;
   - the FSK or OFDM rules.
3. **What the run finds:** a clock offset past the frame (ADR 1005).

Every error starts with the field's name. In C# the `ParamName` is `config`. A non-list where
a list goes is a `ValueError` in Python.

Every config that passed before still passes, and every one that failed still fails. Only the
error that is reported, and its message, change.

## Consequences

- **Same tables in both languages:** `test_link_check_order.py` and
  `LinkCheckOrderTests.cs`.
  - One bad value for each of the 30 fields, each named on its own.
  - Every pair of bad fields, where the earlier one is named (435 pairs).
  - 17 configs that break a rule across fields, each with every bad field that does not
    overlap it, where the field is named.
  - Unpaired multipath lists, and empty lists.
  - Python only: scalars where lists go.
- **Failed before:** 155 of 492 Python tests and 346 of 482 C# tests, run before the
  unpaired-list and empty-list tests were added.
- **Mutants:** 13 of 13. The two that dropped the pairing rule's length test survived at first,
  because the run catches unequal lengths later under an internal name. The unpaired-list
  tests were added for them.
- **Still open:** three errors that the run finds still name an internal parameter, in both
  languages:
  - a sample rate (`symbol_rate · samples_per_symbol`) that overflows;
  - an `eb_n0_db` so low that the noise variance overflows;
  - a linewidth over the sample rate past the doubles.

  Each is the channel helper's own error (`sample_rate`/`sampleRate`, `es_n0_db`/`esN0Db`,
  `linewidth_hz`/`linewidthHz`).
