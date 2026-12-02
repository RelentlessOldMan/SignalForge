# ADR 0691: Bray–Curtis at a power-of-2 scale

Status: accepted, 2026-12-02. Amends [ADR 0418](0418-bray-curtis.md).

## Context

The two-record probe of [ADR 0690](0690-spectral-variation-scaled.md) found that `bray_curtis`
returned NaN for records near `2^1023` in both languages. The total `Σ(xᵢ + yᵢ)` overflowed to
`+∞`, the sum of differences did too, and `∞/∞` is NaN. The dissimilarity does not depend on
scale, so the result should be the unscaled one. `bray_curtis_balanced` and
`bray_curtis_gradient` already gave the unscaled result at `2^1020`, `2^−1000` and `2^−1070`.

## Decision

Both records are multiplied by `2^−s`, where `e` is the exponent of the largest value and `b` the
bit length of `N`, with `s = max(0, e + b + 2 − 1023)`. Each term `xᵢ + yᵢ` is below `2^(e+2)`,
so every partial sum of either total is below `2^1023` after the scaling.

The shift goes down only as far as needed, so smaller values keep their bits, and records with
`e + b + 2 ≤ 1023` are not scaled: their results are unchanged to the bit. Records near the
subnormals need no shift up: the ratio of two sums of non-negative terms loses no more than their
rounding.

## Consequences

- Tests in both languages: two pairs past the doubles give the unscaled value to the bit. In the
  second, every `xᵢ + yᵢ` overflows on its own. Both tests failed on the old code in both
  languages.
- Mutants:
  - Caught in both languages: no shift, the shift 2 short, and the shift without the length
    term.
  - The shift 1 short survives, and no input can catch it: with `N < 2^b` the sums stay below
    `2^1024` by more than rounding can add. The extra bit is a spare guard.
- Vectors: both pairs, from exact rationals (`10/17` and `1/13`).
