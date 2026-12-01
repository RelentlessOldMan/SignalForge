# ADR 0661: DFA and rescaled range divide the samples by a power of 2

Status: accepted, 2026-12-01. Amends ADRs [0332](0332-detrended-fluctuation.md) and
[0340](0340-rescaled-range.md).

## Context

The rescaled range `R/S` and its Hurst slope do not depend on the scale of the samples; the DFA
fluctuations `F(s)` are proportional to it and the slope `α` does not depend on it. A parity
probe with the samples times `2^540` found the squared deviations past the doubles: DFA gave
`+∞` fluctuations and a NaN `α`, rescaled range gave `R/S = 0` (finite over `+∞`) and a NaN
Hurst slope, in both languages. At `2^−540` the squares underflow: DFA raised "must fluctuate"
and rescaled range "every box must vary" for samples that do.

## Decision

With `e` the exponent of the largest `|x|` (0 when all are 0), the samples are multiplied by
`2^−e` first. Rescaled range needs nothing more. DFA computes `α` from the scaled fluctuations
and multiplies the reported fluctuations by `2^e` at the end, `+∞` past the doubles and rounded
toward 0 below them. Scaling by a power of 2 commutes with rounding, so results that were in
range do not change.

## Consequences

- Six vectors: DFA alternating at `2^540`, mixed at `2^−540` and walk at `2^1000`; rescaled range
  alternating at `2^540`, noise at `2^−540` and ramp at `2^1019`. All six failed in both
  languages before.
- Mutation checks: the DFA fluctuations without the `2^e` and rescaled range without the scaling
  each failed in both languages.
