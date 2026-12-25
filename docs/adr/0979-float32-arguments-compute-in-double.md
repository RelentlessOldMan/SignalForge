# ADR 0979: Float32 scalar arguments compute in double precision

Status: accepted, 2026-12-25.

## Context

Since NumPy 2 (NEP 50), a Python float combined with an `np.float32` scalar gives a `float32`.
The Python oscillators check `sample_rate`, `phase` and `sync_frequency` through `real`, which
returns a `float`, but some then computed with the raw argument: `dpw_sawtooth` (`sample_rate`,
`phase`), `polyblep_sawtooth`, `polyblep_square`, `polyblep_pwm`, `polyblep_triangle` and `blit`
(`sample_rate`), `hard_sync_sawtooth` (`sync_frequency`). An `np.float32` argument made the
PolyBLEP step `|f|/fs`, the DPW scale `fs/f/4` and the sync ratio float32, so the samples
differed from the same numbers given as doubles. `blit` rounded `fs/(2|f|)` to float32 before
taking its floor, so past `2^24` it could pick fewer harmonics than the double rule (e.g.
`2^25` for `2^25 + 1.5`). C# converts a `float` argument to `double` and computes the same as
for the double. Found by a deep review of the waveforms module.

## Decision

Each of these takes the checked value as a `float` and computes with it only. An `np.float32`
scalar is the same number as the double it converts to, and gives the samples that double gives.

## Consequences

- Python only; no vectors, since JSON numbers are doubles. A Python test calls every oscillator
  with `np.float32` arguments and with the same values as doubles and requires equal float64
  samples, plus `blit` at `fs/(2f) = 2^25 + 1.5`. Mutants 8 of 8.
