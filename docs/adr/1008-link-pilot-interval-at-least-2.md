# ADR 1008: The link's pilot interval is at least 2

Status: accepted, 2026-12-27.

## Context

With the equalizer, the link's `pilot_interval = K` puts a pilot at every `K`-th symbol after the
preamble. `bit_errors` and `evm` skip the preamble and the pilots. The config took any `K ≥ 1`,
the same range as the equalizer's own `pilot_interval`.

With `K = 1`, every symbol after the preamble is a pilot, so nothing is left to compare. Both
languages then failed inside `bit_errors`, with its own message about empty arrays (C#
`ParamName` `measured`). The deep review of the link module found this while adding vectors
for every config field: a mutant that read every `pilot_interval` as 1 still raised in every
case.

When `K ≥ 2`, the `m ≥ 1` symbols after the preamble hold `⌊m/K⌋ < m` pilots, so at least one
data symbol always remains. The equalizer rules already require `preamble_symbols <
num_symbols`, which gives `m ≥ 1`.

## Decision

The link's `pilot_interval` must be at least 2. It is a check on the field itself: "pilot_interval
must be at least 2" in Python, and the same message with `PilotInterval` in C#. The equalizer
functions (`lms_equalizer`, `dfe_equalizer`) keep `K ≥ 1`. There, every output can be a pilot,
and nothing is compared.

No config that ran before is refused now: `K = 1` always failed.

## Consequences

- A test in each language checks that `K = 1` is named and that `K = 2` compares the 16 data
  symbols of 32. Both failed before. The vector `qpsk_link_config.pilot_1` is added.
- Mutants: 2 of 2. These are the old bound, one in each language.
