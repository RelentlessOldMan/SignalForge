# ADR 0990: Channel check order

Status: accepted, 2026-12-25.

## Context

ADR 0834 has both languages check arguments in the same order. A deep review of the channel
module found three more places where they differed. `multipath` in C# checked each path's delay
and then its gain, path by path, while Python checked every delay, then every gain, so delays
`[0, -1]` with gains `[NaN, 1]` named `gains` in C# and `delays` in Python. Python's
`clock_drift` read both ppm values as numbers before checking either range, so a `ppm_start` of
2e5 with a NaN `ppm_end` named `ppm_end`; C# named `ppmStart`. Python's `memory_polynomial_fit`
read both counts before one joint check, "orders and delays must be at least 1".

## Decision

A scalar is checked in full, its type and then its range, before the next scalar; Python's
`clock_drift` and `memory_polynomial_fit` move, and each message names one argument. An array's
elements are checked one rule at a time, every delay before every gain; C#'s `Multipath` moves.

## Consequences

- Both languages change. Tests in both pin the order; two Python tests now expect the
  separate messages. The vectors are unchanged. Mutants 4 of 4.
