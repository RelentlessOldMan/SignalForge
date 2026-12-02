# ADR 0693: Cronbach's alpha and ICC(3,1) at a power-of-2 scale

Status: accepted, 2026-12-02. Amends [ADR 0380](0380-cronbach-alpha.md) and
[ADR 0381](0381-icc-consistency.md).

## Context

A probe ran every vector case with its float arrays scaled so the largest value was near
`2^1023` or `2^−1000`. Among other things, it found that `cronbach_alpha` and `icc_consistency`
failed at both ends, in both languages:

- near `2^1023`, the column totals and the squared deviations overflowed, and the result was NaN;
- near `2^−1000`, the squared deviations underflowed to 0, and the call raised "the subject
  totals must not all be equal" or "the subjects do not differ".

Both values are ratios of variances, so they do not change when every entry is multiplied by the
same factor.

## Decision

Take `e` as the exponent of the largest `|entry|`. When `|e| > 200`, the entries are multiplied
by `2^−e` before anything else, which is exact for normal values. This is the same threshold as
[ADR 0687](0687-higuchi-katz-scaled.md). It leaves about 800 bits of room above for the sums and
squares, and below for the squares of deviations, so even matrices with billions of entries
stay in range.

Entries with `|e| ≤ 200` are not scaled, so their results are unchanged to the bit. Deviations
far smaller than the largest entry can still underflow once squared. That is the precision
limit, and the existing errors cover it.

## Consequences

- Tests in both languages: a 3 × 4 matrix times `2^1020`, `2^−1000` and `2^−1060` (subnormal)
  gives exactly the unscaled value. All of these failed on the old code.
- Mutants caught in both languages: no scaling (Python, threshold 2000), scaling only down, only
  up, and with the sign of the shift flipped.
- Vectors from exact rationals: Cronbach's three items times `2^1020` (`21/29`) and the offset
  rows times `2^−1000` (1); Shrout and Fleiss' table times `2^1020` and the offset raters times
  `2^−1060` (1).
- The same probe flagged many other ops. Most are not faults: their outputs really are past the
  doubles (filters, transforms, deviations in the input's units), or they are not homogeneous
  (clippers, quantizers, amplifier models, and time arguments that scale with the samples). The
  ones still to check are in `docs/status.md`.
