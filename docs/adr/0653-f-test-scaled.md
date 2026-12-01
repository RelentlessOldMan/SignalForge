# ADR 0653: The harmonic F-test scales samples past 2^±500

Status: accepted, 2026-11-30. Amends ADR [0080](0080-harmonic-f-test.md).

## Context

The F-test forms `|μ|²`, `Σ U_j²·|μ|²` and `Σ |X_j − μ·U_j|²`. A parity probe with one sample
at 1e308 found these squares overflowing, so every `F` and p-value was NaN (`∞/∞`) in both
languages. With samples near `2^−1000` the squares underflow to 0, so `F = 0` and `p = 1`,
whatever the input. `F` and `p` do not depend on the scale of the samples, and `μ` is
proportional to it.

## Decision

With `e` the exponent of the largest real or imaginary part (`2^e ≤ |part| < 2^(e + 1)`), when
`|e| > 500`, the samples are multiplied by `2^−e`, both parts separately, before the tapered
transforms, and `μ` is multiplied by `2^e` at the end (`+∞` past the doubles). Scaling by a power
of 2 commutes with rounding, so for samples with `|e| ≤ 500` nothing changes. When some samples are
far smaller than the largest, they can lose bits in the subnormal range; they are then far below
the rounding of the sums.

## Consequences

- Three new vectors, the hand-derived case `f_test_length_two` times `2^1022`, `2^−1000` and
  `i·2^1022`. All three failed in both languages before.
- Mutation checks: ignoring the imaginary parts failed the imaginary case; not scaling `μ` back
  failed all three; not scaling tiny samples (Python) failed the tiny case.
- Line removal calls the F-test, so it gains the same range for its detection; its own
  subtraction and PSD are unchanged.
