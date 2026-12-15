# ADR 0843: Decay time with the slope past the doubles

Status: accepted, 2026-12-14. Amends ADR 0184.

## Context

`decay_time` (and `reverberation_time`, `early_decay_time` and `decay_curvature` through it)
formed the slope in dB/s as `m·fs`, `m` the least-squares slope per sample, then returned
`−60/(m·fs)`. Found in the review of ADRs 0161 to 0180:

- `decay_time([0, −10, −20, −30], 1e308)`: `m·fs = −1e309` overflows to `−inf`, and the time is
  0 in both languages where `6/fs = 6e-308` is right.
- `decay_time([0, −1e-20, …, −4e-20], 1e-305, start_db=−0.5e-20, stop_db=−2.5e-20)`: `m·fs`
  underflows to 0, and both raised "the decay slope must be negative" for a decay that falls.
  The time, `6e325`, is past the doubles: `+inf`.

## Decision

The sign test is on `m`. Where `m·fs` is `−inf`, the time is `−60/m/fs`: `−60/m` is finite and
positive, so the division is exact to rounding. Where `m·fs` underflows to `−0`, the time is
`+inf`. C# gets it from `−60/−0`; Python divides `−60/m/fs`, since a float division by zero
raises there.

## Consequences

- 2 vectors (`decay_time.rate_past_the_doubles`, `decay_time.slope_underflows`), worked in
  fractions by the generator. A Python and a C# test. All of them fail on the old code.
- Mutants 5 of 6. In C#, the `m·fs == 0` branch first written was equivalent to the plain
  division, so it was removed.
