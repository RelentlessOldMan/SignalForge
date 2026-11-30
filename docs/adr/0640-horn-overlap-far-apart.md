# ADR 0640: Horn's overlap with values far apart in size

Status: accepted, 2026-11-30. Amends ADR 0574.

## Context

`horn_overlap` divided both records by the larger of their largest values, then summed the
terms `a ln(1 + b/a) + b ln(1 + a/b)`. Three faults followed, in both languages:

- When one value of a kind was more than the largest double times the other, as 1e10 is
  beside 1e−300, `a/b` overflowed to ∞ and so did the sum: `horn_overlap([1e10, 1],
  [1e−300, 1])` was 1, where the overlap is 0.0577.
- A record far smaller than the other summed to 0 after the division. Python raised
  `ZeroDivisionError` and C# gave NaN.
- Values below the other record's top by more than the double range rounded to 0, even when
  their kind held all the shared information.

A comparison of the old and new code while moving the overlap indices to in-order sums found
the second; probing it found the others.

## Decision

- Each term is formed from the smaller value `lo` and the larger `hi`, as
  `hi ln(1 + lo/hi) + lo ln(1 + hi/lo)`. The first part is `lo` when `lo/hi < 2^−53`, where
  `ln(1 + r) = r` to double precision. The second is `lo (ln hi − ln lo)` when `hi/lo` is past
  the largest double, where `ln(1 + hi/lo)` and `ln(hi/lo)` agree to double precision.
- The records are scaled by `2^−k` only, with `k` the least that keeps the totals and terms
  finite: `k = max(0, e + bits(n) + 1 − 1023)`, where the largest value is below `2^e` and `n`
  has `bits(n)` binary digits. Most records are not scaled at all.

## Consequences

- Results can differ from before in the last bits, since the division by the top is gone.
- Limitation: when `k > 0`, values below `2^(k − 1074)` lose bits or round to 0. If a whole
  record rounds to 0 that way, the overlap is `invalid_argument` ("too far apart in size").
- The vector generator now forms each exact term without cancellation, as
  `a ln(1 + b/a) + b ln(1 + a/b)` in 60-digit decimal with a series for small arguments; the
  direct form loses a term near 1e−300 beside one near 1e10.
- C#'s `Spectral.LogP1` formed `ln(1 + x)·x` before dividing by `x`, which overflowed for `x`
  above about 2.5e305; it now returns `ln x` for `x ≥ 2^53`, where `1 + x` rounds to `x`. This
  fixes every caller with an argument that large. Python's `math.log1p` had no such fault.
- New vectors: `horn_overlap.term_ratio_overflows`, `.tiny_term_alone`, `.records_apart`,
  `.totals_overflow_tiny_shared` and the error case `.too_far_apart`; all 5 failed in both
  languages before the change, and C#'s `LogP1` failed the fourth until its own fix. Mutation
  checks, in each language: always taking `hi·log1p(lo/hi)` failed 2 cases, always
  `lo·log1p(hi/lo)` 4, no scaling 2, and no check for a total of 0 1.
