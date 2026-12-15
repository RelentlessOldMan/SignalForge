# ADR 0851: SchroederReverb's errors name its own parameters

Status: accepted, 2026-12-14. Follows ADRs 0841 and 0847 to 0850.

## Context

From the ADR 0841 lead: C# `SchroederReverb` passes each comb delay and gain, and each all-pass
delay and the all-pass gain, to `CombFilter` and `AllpassComb`, whose checks named their own
parameters. `combs: [3, 0]` and `allpasses: [2, 0]` named `delay`, and `combGains: [0.5, 1]` and
`allpassGain: 1` named `gain`.

## Decision

`SchroederReverb` checks them itself, after the lengths and before `mix`, and names `combs`,
`combGains`, `allpasses` and `allpassGain`. The bounds are the callees': a delay at least 1, a gain
with `|g| < 1` (NaN and infinities fail it). The callees' checks stay and are no longer reached
from here.

The all-pass gain is checked only when there is an all-pass, as before: with `allpasses: []` it is
unused, and both languages accept any value. Rejecting it there would change both languages for a
value that has no effect, so it is left as it is.

Python raises `ValueError` without a name, so it is unchanged.

## Consequences

- `SchroederReverbTests.ErrorsNameTheReverbsParameters` fails on the old code.
- Mutants 9 of 9, including dropping the all-pass guard.
