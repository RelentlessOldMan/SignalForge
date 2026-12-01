# ADR 0669: The slicer takes the rate by its exact remainder

Status: accepted, 2026-12-01.

## Context

`slicer` gates `x[n]` on `p = frac((rate/fs)·n) < duty`, with `(rate/fs)·n` unreduced. At
`rate/fs = 1e308` the product overflowed from the third sample, `p` was NaN and every sample
from there was silently zeroed, where `p = 0` passes them all; where `rate/fs` itself overflows
it was NaN throughout. Both languages did the same. Unlike the tremolo, phaser, auto-pan and
ring modulator, whose conventions reject a phase that overflows, the slicer's convention has no
such rule. ADRs 0667 and 0668 fixed the same fault in the tones and oscillators.

## Decision

`ν = fmod(rate, fs)/fs` (exact, `0 ≤ ν < 1`) in place of `rate/fs`; it differs from the exact
ratio by a whole number, which `frac` removes. For `rate < fs` nothing changes.

## Consequences

- Every finite rate gives the gate at its alias, to rounding.
- Vectors (`frequency_ratio.json`, 4 new cases): `rate/fs = 2^40 + 1/4, 2^60, 1e308` at `fs = 1`
  and `2^2000/3` at `fs = 3·2^−1000`, the gate computed exactly in fractions.
