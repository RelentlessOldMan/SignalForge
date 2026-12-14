# ADR 0829: Delta coefficients on scaled frames

Status: accepted, 2026-12-14. It amends ADR 0158, from the review of ADRs 0141 to 0160.

## Context

`delta` took the differences `c[t+n] − c[t−n]` of the frames as given, in both languages. Near
the largest double a difference passed it, even when the delta, after `1/(2 Σ n²)`, is finite.
For example, `delta([[2^1023], [−2^1023], [2^1023]], 1)` gave `−inf, 0, inf` instead of
`−2^1023, 0, 2^1023`.

## Decision

- The frames are divided by `2^s`, exactly, with `s` the largest value's exponent when it
  passes 500, and 0 otherwise.
- Each delta is multiplied by `2^s` after the division by `2 Σ n²`. A delta past the doubles is
  `inf`.
- Within the band nothing changes: the results are the old ones to the bit.
- Small frames are not scaled up. A difference of two doubles is exact when they are close and
  rounds once otherwise, so tiny frames lose nothing a caller can see, as in ADR 0828.

## Consequences

- A vector worked in Fractions: `delta.huge`.
- Tests in both languages check frames times `2^1023` against the unscaled deltas, bit for bit.
