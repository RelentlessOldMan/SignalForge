# ADR 0656: Energy separation scales each five samples by a power of 2

Status: accepted, 2026-11-30. Amends ADR [0189](0189-energy-separation.md).

## Context

DESA-2 forms `ψ[x] = x[n]² − x[n−1]·x[n+1]` and `ψ[y]` from differences two samples apart, then
`c = 1 − ψ[y]/(2ψ[x])` and the amplitude `2ψ[x]/√ψ[y]`. A parity probe with every sample times
`2^−540` found both energies underflowing to 0, so every frequency and amplitude was NaN in both
languages. Near the top of the doubles they overflow, and `∞/∞` gives NaN again. The frequency
does not depend on the scale of the samples; the amplitude is proportional to it.

## Decision

Each output `n` uses the five samples `x[n−2] … x[n+2]`. With `e` the exponent of the largest of
those five (`2^e ≤ |x| < 2^(e + 1)`, 0 when all five are 0), they are multiplied by `2^−e` before
the energies, and the amplitude is multiplied by `2^e` at the end (`+∞` past the doubles). Each
window gets its own `e`, so a quiet stretch of a signal is not scaled by a loud one elsewhere.
Scaling by a power of 2 commutes with rounding, so results that were in range do not change. A
sample far smaller than the largest of its five can lose bits in the subnormal range, where it is
far below the rounding of the energies.

## Consequences

- Four vectors: an impulse at `2^−540` and at `2^1022`, the cosine case at `2^−540`, and impulses
  at `2^600` and `2^−600` in one signal. All four failed in both languages before.
- Mutation checks: one `e` for the whole signal failed the two-impulse case; not scaling the
  amplitude back failed seven vectors; taking `e` from two of the five samples (C#) failed three.
