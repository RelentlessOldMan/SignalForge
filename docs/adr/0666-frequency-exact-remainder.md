# ADR 0666: Responses take the frequency by its exact remainder

Status: accepted, 2026-12-01.

## Context

`goertzel`, `fir_response`, `fir_group_delay`, `sos_response`, `sos_group_delay` and
`modulation_transfer` evaluate a sum `Σ c_n e^(−2πi (f/fs) n)` at any finite frequency. Each is
periodic in `fs`, but the phase was formed as `2π·(f/fs)·n` unreduced. At `f/fs = 2^60`, a whole
number, the results were off by up to 40% from the value at 0 Hz; at `f/fs = 1e308` the phase
overflowed and they were NaN; and where `f/fs` itself overflows they were NaN, though the
fractional part of the exact ratio is defined. Both languages did the same. ADR 0665 fixed
the same fault in the MUSIC pseudospectrum.

## Decision

Each takes `ν = fmod(f, fs)/fs` in place of `f/fs`. IEEE `fmod` (NumPy `fmod`, `math.fmod`,
C# `%`) is exact, so `ν` is the fractional part of the exact ratio rounded once, `|ν| < 1`, and
`2π·ν·n` cannot overflow. For `|f| < fs`, `fmod(f, fs) = f`, so no value changes there.

## Consequences

- Every finite frequency gives the value at its alias, to rounding.
- Vectors (`frequency_ratio.json`): `f/fs = 2^40 + 1/4, 2^60, 1e308, −1.7e308` at `fs = 1` and
  `±2^2000/3` at `fs = 3·2^−1000`, expected from the defining sums at the exact alias.
- Not changed here: functions that produce a signal at a frequency (tones, frequency offset
  and shift, LFO effects), whose conventions form the phase as `2π·(f/fs)·n` by design; they are
  a separate lead.
