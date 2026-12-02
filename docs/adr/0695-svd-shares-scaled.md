# ADR 0695: SVD entropy and Fisher information at a power-of-2 scale

Status: accepted, 2026-12-02. Amends [ADR 0342](0342-svd-entropy.md) and
[ADR 0351](0351-fisher-information.md).

## Context

The every-op probe of [ADR 0693](0693-cronbach-icc-scaled.md) flagged `svd_entropy` and
`fisher_information` near `2^1023`. Checked with a 12-sample record at order 3:

- At `2^1020`, Python's SVD overflowed and gave `−0.0` and `0.0` instead of 0.99 and 0.022. C#'s
  one-sided Jacobi squares the columns and overflowed too.
- At `2^−1000`, C#'s squares underflowed, and Python's Fisher information moved. At `2^−1060`
  (subnormal), both values drifted in both languages.

Both values depend only on the shares `σ/Σσ`, and every singular value scales with the samples.

## Decision

Take `e` as the exponent of the largest `|sample|`. When `|e| > 200`, the samples are multiplied
by `2^−e` before the embedding, exactly, as for Cronbach's alpha (ADR 0693). Samples with
`|e| ≤ 200` are not scaled, so their results are unchanged to the bit.

## Consequences

- Tests in both languages: twelve dyadic samples times `2^1020`, `2^−1000` and `2^−1060` give
  exactly the unscaled value. Five of the six failed on the old code in Python, and all six in
  C#.
- Mutants caught in both languages: scaling only down, scaling only up, and the sign of the
  shift flipped.
- Vectors:
  - the twelve samples times `2^1020`;
  - 1, 2, 3, 4 times `2^−1060`.

  Each expected value is the unscaled one from the generator's exact Gram matrix, since the
  shares do not depend on the scale.
