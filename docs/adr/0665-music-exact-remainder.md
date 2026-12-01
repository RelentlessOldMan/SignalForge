# ADR 0665: MUSIC reduces the frequency by the exact remainder

Status: accepted, 2026-12-01. Amends [ADR 0664](0664-music-pseudospectrum.md).

## Context

ADR 0664 took the steering vector's phase from `c_i = (f/fs)·i`, reduced to `c_i − round(c_i)`.
For finite arguments that product can overflow: `f/fs = 1e308` is a whole number, so every
phase is a whole turn and `P(f) = P(0)`, but `(f/fs)·4` is `+inf` and the result was NaN in both
languages. `f/fs` itself overflows when `f` is large and `fs` small, though the fractional part
of the exact ratio is still defined.

## Decision

The phase starts from `q = fmod(f, fs)/fs`, `c_i = q·i`. IEEE `fmod` (C# `%`, NumPy `fmod`) is
exact, so `q` is the fractional part of the exact ratio rounded once, `|q| < 1`, and `c_i`
cannot overflow. The same rule gives the same doubles in both languages.

## Consequences

- `P` is finite at every finite frequency and rate; past `2^52·fs` it is `P(0)` or the value
  at the exact ratio's alias.
- Vectors: `f/fs = 2^2000/3` (fractional part exactly 1/3) and `f/fs = 1e308, −1.7e308`
  (whole numbers), expected from exact rationals in the generator.
