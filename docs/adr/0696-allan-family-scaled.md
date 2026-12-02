# ADR 0696: the Allan-family deviations at a power-of-2 scale

Status: accepted, 2026-12-02. Amends [ADR 0327](0327-allan-deviation.md),
[ADR 0328](0328-modified-allan-deviation.md), [ADR 0329](0329-hadamard-deviation.md) and
[ADR 0331](0331-time-deviation.md).

## Context

The every-op probe of [ADR 0693](0693-cronbach-icc-scaled.md) flagged the Allan, modified Allan,
Hadamard and time deviations. Each deviation is the root of a mean of squared differences, so it
scales with the samples. In both languages:

- With samples near `2^1023`, the squares overflowed. The deviations came out `∞`, or NaN where
  a mean had already overflowed, though the true values are near `2^1020`.
- With samples near `2^−1000`, the squares underflowed and the deviations came out 0.

## Decision

Take `e` as the exponent of the largest `|y|`. When `|e| > 200`, `y` is multiplied by `2^−e`
before the means, and each deviation by `2^e` after the root, both exactly, as in
[ADR 0693](0693-cronbach-icc-scaled.md). The time deviation follows from the modified Allan
deviation. Samples with `|e| ≤ 200` are not scaled, so their results are unchanged to the bit.

## Consequences

- Tests in both languages: sixteen dyadic samples times `2^1020`, `2^−1000` and `2^−1060` (the
  time deviation without `2^−1060`, where its `τ/√3` product rounds again) give exactly the
  unscaled deviations times the same power of 2. All 11 tests failed on the old code in both
  languages.
- Mutants caught in both languages:
  - the scale's sign flipped;
  - the scale-back dropped, per function;
  - scaling only down, or only up (C#).
- Vectors: thirteen of the samples times `2^1020` and `2^−1000` in each of the four suites. Each expected
  value is the exact unscaled deviation times that power of 2, with `abs` 0 so that a deviation
  lost to 0 fails.
