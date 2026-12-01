# ADR 0668: The oscillator phase takes the frequency by its exact remainder

Status: accepted, 2026-12-01.

## Context

Every oscillator built on the cycle phase `u = frac((f/fs)·n + phase)` (sawtooth, square,
triangle, and through them the band-limited, PolyBLEP, PWM, hard-sync and wavetable oscillators)
formed `(f/fs)·n` unreduced. At `f/fs = 2^60` the fraction was lost (a sawtooth with phase 1/4
gave −A where `u = 1/4` gives −A/2), at `f/fs = 1e308` the product overflowed and `u` was NaN
from the third sample, and where `f/fs` itself overflows it was NaN throughout. No error was
raised. Both languages did the same. ADR 0667 fixed the same fault in the tones.

## Decision

The shared helper (Python `_cycle`, C# `Waveforms.Cycle`) forms `ν = fmod(f, fs)/fs` (exact, `|ν| < 1`)
in place of `f/fs`. `ν` differs from the exact ratio by a whole number, which `frac` removes, so
`u` is unchanged in exact arithmetic; for `|f| < fs` nothing changes at all.

## Consequences

- Every finite frequency gives the oscillator at its alias, to rounding.
- Vectors (`frequency_ratio.json`, 18 new cases): sawtooth, square and triangle at
  `f/fs = 2^40 + 1/4, 2^60, 1e308, −1.7e308` at `fs = 1` and `±2^2000/3` at `fs = 3·2^−1000`,
  phase 1/4 cycle, `u` computed exactly in fractions.
- Not changed: `chirp`. Its phase `2π·(ν₀·n + (ν₁ − ν₀)·n²/(2N))` is not periodic in either end
  frequency alone (a whole-number shift of `ν₁` changes the sweep by `n²/(2N)` turns), so it
  cannot be reduced the same way; it stays accurate only while `ν·n` keeps its fraction.
