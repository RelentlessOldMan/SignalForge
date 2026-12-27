# ADR 1007: The link names what its channel cannot hold

Status: accepted, 2026-12-27. It closes the item ADR 1006 left open.

## Context

After ADR 1006, every config error from `qpsk_link` named a config field, with three
exceptions. In each one, the config passed every check, and a channel helper then refused what
the link handed it. The error named the helper's parameter, and in C# its `ParamName` was not
`config`:

- `symbol_rate · samples_per_symbol` past the doubles (for example `symbol_rate` 1e308).
  `frequency_offset` then refused the infinite sample rate, under `sample_rate`/`sampleRate`.
- `phase_noise_linewidth_hz / fs` so large that the phase-noise step is past the doubles (for
  example `symbol_rate` 1e-308 and `phase_noise_linewidth_hz` 1e300). `phase_noise` refused it
  under `linewidth_hz`/`linewidthHz` (ADR 0993).
- `eb_n0_db` so low that the noise variance overflows (for example −1e308). `awgn` refused it
  under `es_n0_db`/`esN0Db`.

All three happen in every chain: single-carrier, FSK and OFDM.

## Decision

The link checks each of these itself, before it calls the helper, with the helper's own
arithmetic, so that it refuses exactly what the helper would:

- `fs = symbol_rate · samples_per_symbol` must be finite. The message starts with
  `symbol_rate`.
- `sqrt(2π · (phase_noise_linewidth_hz / fs))` must be finite. The message starts with
  `phase_noise_linewidth_hz`.
- `signal_power · samples_per_symbol · 10^(−Es/N0/10)` must be finite, with `Es/N0 = eb_n0_db
  + 10 log10(bits per symbol)` and the chain's signal power. The message starts with
  `eb_n0_db`.

The first two depend only on the config. They are the rules across fields that come right
after the multipath pairing rule. The third depends on the chain's signal power, so it is one
of the things the run finds; it is checked just before the noise is added. In C# each is an
`ArgumentOutOfRangeException` with `ParamName` `config`.

No config that ran before is refused now. The helpers already refused these three configs, and
the link now refuses them first under the field's name.

## Consequences

- Each of the three, in each of the three chains, is named. That is 9 cases in each language,
  and all 9 failed before in each.
- The check-order tables (ADR 1006) gain the three as rules: every bad field is still named
  before them.
- Mutants: 7 of 7 (Python 4, C# 3).
