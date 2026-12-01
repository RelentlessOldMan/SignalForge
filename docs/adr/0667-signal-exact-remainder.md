# ADR 0667: Tones, FM tones, frequency offset and shift take the frequency by its exact remainder

Status: accepted, 2026-12-01.

## Context

`tone` (and so `multitone`), `fm_tone`, `frequency_offset` and `frequency_shift` formed the phase
as `2π·(f/fs)·n` unreduced. Where `f/fs` is large the product loses the fraction: at
`f/fs = 2^60` (a whole number of turns per sample) the samples were not those of 0 Hz, at
`f/fs = 1e308` the phase overflowed and every sample was NaN, and where `f/fs` itself overflows
(a subnormal rate) they were NaN as well. No error was raised. Both languages did the same.
`ring_modulate` and the LFO effects reject a phase that overflows instead, by their conventions.
ADR 0666 fixed the same fault in the response evaluators.

## Decision

Each takes `ν = fmod(f, fs)/fs` in place of `f/fs` (NumPy `fmod`, `math.fmod`, C# `%`, all exact),
so `|ν| < 1` and the phase is `2π·ν·n + φ`. For `|f| < fs`, `fmod(f, fs) = f`, so no value changes
there.

## Consequences

- Every finite frequency gives the signal at its alias, to rounding.
- Vectors (`frequency_ratio.json`, 27 new cases): complex and real tones, frequency offset and
  FM tones at `f/fs = 2^40 + 1/4, 2^60, 1e308, −1.7e308` at `fs = 1` and `±2^2000/3` at
  `fs = 3·2^−1000`, plus frequency shift at the whole-number ratios, expected from the defining
  formulas at the exact alias.
- Not changed here: `chirp`, the band-limited oscillators (`sawtooth`, `square`, `triangle`,
  `pwm`), whose phase and step size are formed from `f/fs` unreduced, and `ring_modulate` and the
  LFO effects, which reject an overflowing phase by design.
