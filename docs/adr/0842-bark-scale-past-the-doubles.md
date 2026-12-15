# ADR 0842: Bark scale past the doubles

Status: accepted, 2026-12-14. Amends ADR 0163.

## Context

`hz_to_bark` computed `26.81 f/(1960 + f)`. Above about `6.7e306` the product `26.81 f` passes
the doubles, so both languages gave infinity (Python with overflow warnings) where the scale is
at its limit, `26.28 + 0.22 (26.28 - 20.1) = 27.6396`. Any finite `hz` is a valid argument.

## Decision

For `f > 1e300`, compute `26.81/(1960/f + 1)`. There `1960/f + 1` rounds to 1, so the result is
26.81 exactly, the correctly rounded value of the true ratio. Below `1e300` the old expression is
kept, so no existing value moves. Python masks the inputs of each branch so neither warns.

## Consequences

- Vectors at `1e307` and the largest double, expected 27.6396 from exact fractions.
- A Python and a C# test fail on the old code. Mutants 5 of 5.
