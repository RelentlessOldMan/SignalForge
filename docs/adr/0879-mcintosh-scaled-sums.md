# ADR 0879: McIntosh and Hurlbert sums are scaled when they leave the doubles

Status: accepted, 2026-12-15.

## Context

The McIntosh dominance (ADR 0539) and evenness (ADR 0540) form `N = Σ xᵢ` and `Σ xᵢ²`, and
Hurlbert's PIE (ADR 0548) forms `N`, in plain doubles. Each value is scale-free or close to it, but
the sums are not:

- values of `1e160` square past the largest double, and both McIntosh measures gave `−∞`;
- values of `1e-200` square to 0, and the evenness of `[1, 1, 3]·1e-200` came back 2.37, outside
  its range of 0 to 1 (`1e-160` squares into the subnormals and lost four digits);
- a total past the largest double gave NaN in all three.

Found by the fuzz of functions that take a record of extreme finite values (ADR 0877).

## Decision

- Let `2^e` be the power of 2 just above the largest value. Sums of `xᵢ 2^−e` cannot overflow, and
  the largest term is at least 1/4, so the squares no longer underflow where it matters. Scaling
  by a power of 2 is exact.
- Dominance: when `N` or `Σ xᵢ²` is not finite, the result is `(N′ − U′)/(N′ − √(N′ 2^−e))`, the
  primes for the scaled sums.
- Evenness (scale-free): when `Σ xᵢ²` is not finite or below the smallest normal double, the
  scaled sums go into the same formula.
- Hurlbert's PIE: when `N` is not finite, the shares are `xᵢ 2^−e/N′` and the factor
  `N/(N − 1)` is `N′/(N′ − 2^−e)`.
- Every record whose sums were finite (and, for the evenness, normal) keeps the old form, so
  those results are unchanged bit for bit.

## Consequences

- These measures are correct to rounding for any finite record they accept.
- The scaled path costs another pass over the record, only when the plain sums fail.
