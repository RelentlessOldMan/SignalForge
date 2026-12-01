# ADR 0663: Teager energy and aggregated variance divide the samples by a power of 2

Status: accepted, 2026-12-01. Amends ADRs [0188](0188-teager-energy.md) and
[0355](0355-aggregated-variance.md).

## Context

The Teager-Kaiser energy `|x[n]|² − Re(x[n−1]·conj x[n+1])` is proportional to the square of the
scale of the samples. A parity probe with the samples times `2^540` found both products past the
doubles, `∞ − ∞`, NaN in both languages, where the value is `±∞`; at `2^511` the squares overflow
while the difference, `±2^1022`, does not. The aggregated-variance values are proportional to the
square of the scale and the Hurst exponent does not depend on it: at `2^540` the values were `+∞`
and the exponent NaN, and at `2^−540` the values underflowed and the function raised "block
means that vary" for means that do.

## Decision

With `e` the exponent of the largest `|x|` (of the largest real or imaginary part for complex
Teager input; 0 when all are 0), the samples are multiplied by `2^−e` first. Teager multiplies
each `ψ` by `2^(2e)` at the end. Aggregated variance runs its "vary" check and its slope on the
scaled values and multiplies the reported values by `2^(2e)` after. Past the doubles that is
`±∞`, below them it rounds toward 0. Scaling by a power of 2 commutes with rounding, so results
that were in range do not change.

## Consequences

- Six vectors: Teager on the hand case at `2^511` (finite) and `2^540` (`±∞`) and the complex tone
  at `2^512`; aggregated variance on pairs at `2^540` (values `+∞`, Hurst 1), odd blocks at
  `2^−540` (values 0, Hurst 0) and noise at `2^520`. All six failed in both languages before.
- Mutation checks: `2^e` in place of `2^(2e)` in both functions (Python and C#), and the real C#
  Teager without the factor, each failed.
