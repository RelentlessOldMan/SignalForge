# ADR 0751: Weighted cross-validation lowers a smoothing far above the weights

Status: accepted, 2026-12-08. Amends [ADR 0746](0746-whittaker-eilers-weighted-cv.md).
Superseded by [ADR 0754](0754-whittaker-eilers-cv-unweighted-direct.md): with each refit solved
directly (ADR 0753) the lowering changed nothing, and it was removed.

## Context

The review of ADR 0746 found that weights far below the smoothing raise "the weighted system is
singular in doubles" where the exact score is finite: samples `[1, 2, 0.5, 3, 1.5]`, weights
`10⁻³¹⁰`, `λ = 1`, order 2. Weights of `10⁻³⁰⁸` still worked.

The rows of the weighted QR's `R` come from two blocks: the differences, scaled near `2^900`, and
`√(w/λ)` times the same power of 2. At `w/λ = 10⁻³¹⁰` the two lie about `2^515` apart. The ratios
`R[i, k]/R[k, k]` in Takahashi's recurrence then reach about `10¹⁵⁴`, their products overflow, and
`Ω_ii` becomes NaN.

## Decision

With weights, if the largest weight is below `λ·2⁻⁶⁰⁰`, the smoothing is lowered to `2⁶⁰⁰` times
the largest weight before solving. Both languages compare with `ldexp`/`Math.ScaleB`, which round
alike, so they decide alike.

The result is unchanged to far below rounding. The score depends on the weights and `λ` only
through `w/λ` (with the weights' scale cancelling in the mean). As `w/λ → 0`, the trend and each
leave-one-out refit tend to the weighted least-squares polynomial of degree `order − 1`, with a
relative change of about `(w/λ)/c`. Here `c` is the smallest nonzero eigenvalue of `D_dᵀD_d`,
about `(π/n)^(2d)`, which is still above `2⁻³⁴⁰` at `n = 10⁹`, order 6. At the floor the change
is below `2⁻²⁶⁰`. Measured against exact rationals, at 12 samples the score at `w/λ = 2⁻¹⁰⁰`
already equals the limit at `2⁻¹⁰²⁰` to the double.

## Consequences

- Weights from `10⁻²⁰⁰` down to the least subnormal against `λ` of 1 and `10³⁰⁰` agree with exact
  leave-one-out refits to `10⁻¹⁴`. Two vectors from exact rationals cover it in both languages.
- Mutants 6 of 6: the floor never applied, applied everywhere, or set at `2¹⁰³⁰`.
- Weights spread over many decades are a separate case (the smallest against the largest) and
  are not changed here.
