# ADR 0746: Whittaker–Eilers cross-validation with weights

Status: accepted, 2026-12-07. Amends [ADR 0726](0726-whittaker-eilers-cross-validation.md). Its
leave-one-out errors are superseded by [ADR 0753](0753-whittaker-eilers-cv-direct-refits.md),
which solves each refit directly.

## Context

ADR 0726 scores the unweighted smoother only: with weights the score needs the diagonal of the
weighted hat matrix `(W + λD_dᵀD_d)⁻¹W`, which ADR 0721's QR solve did not give. The weighted
trend is the least-squares solution of the stacked rows `[S; D_d]`, `S = diag(s)`,
`s_i = √(w_i/λ)`, factored as `QR`. With `Σ = (RᵀR)⁻¹ = (S² + D_dᵀD_d)⁻¹`, the leave-one-out
identity of a weighted linear smoother is `e_i = (x_i − t_i)/(1 − h_ii)`, `h_ii = s_i²Σ_ii`, for
each sample with `w_i > 0`.

## Decision

- **The API.** Python `whittaker_eilers_cv(samples, smoothing, *, order=2, weights=None)`, C#
  `Dsp.WhittakerEilersCv(samples, smoothing, weights, order = 2)` beside the unweighted overload.
  The score is `√(Σ w_i e_i² / Σ w_i)` over the samples with a weight above 0: each is left out
  by setting its weight to 0 and predicted by the trend of the rest, which keep their weights.
  Weights of 1 give ADR 0726's score; a gap (weight 0) is neither scored nor used.
- **The computation.**
  - The weighted QR of ADR 0721, unchanged to the trend's bit, also hands back `R` (the band
    `R[c, c + q]`, `q ≤ d`) and the scaled `s_i`.
  - `Σ` is needed only within the band. Takahashi's recurrence runs on
    `Ω = diag(R)·Σ·diag(R)` from the last row up, `Ω_ij = −Σ_k (R_ik/R_kk)·Ω_kj` and
    `Ω_ii = 1 − Σ_k (R_ik/R_kk)·Ω_ik`, so no entry carries the `2^±900` scale of `s`.
  - Each error has two forms, and the one whose terms cancel less, by each form's own measured
    cancellation, is taken: the direct `(x_i − t_i)/(1 − h_ii)`, which cancels where `h_ii` is
    near 1 (small `λ`, `t` near `x`), and `(Pt)_i / (s_i²(ΣP)_ii)`, `P = D_dᵀD_d`, which cancels
    where the trend is near a polynomial (large `λ`). Where both are lost (`h_ii = 1` in doubles)
    it raises: the weighted system is singular in doubles.
  - The recurrence's error grows away from `R`'s last row, so the first half of the samples comes
    from the same computation on the samples and weights reversed. This gained 100 to 400 times
    at order 6 and `λ = 10¹⁰`.
  - The mean is taken of `(w/max w)(e/max|e|)²` and scaled back; a score past the largest double
    raises, as before.
- **The rules.** As ADR 0726, and the weights as ADR 0720's: real, as long as the samples, finite
  and at least 0. More than `order` weights must be above 0: leaving one out must leave at least
  `order` to fit, or its refit has no unique value (ADR 0720's rule for one trend is at least
  `order`).

## Consequences

- **Accuracy.** Against exact rational leave-one-out refits at `n = 16`, weights from 0.2 to 3
  with gaps, orders 1 to 6 and `λ` from `10⁻¹²` to `10¹⁰`: within `3·10⁻¹³` relative. These are
  not general bounds. Weights spread over 12 decades lose more: `2.3·10⁻⁸` at order 4 and
  `6.6·10⁻⁸` at order 6, `λ = 10¹⁰`. At `n = 40`, order 6, `λ = 10¹⁰`, weights of 1, each
  sample's error is within `6·10⁻⁹`; ADR 0726's unweighted route gives `3·10⁻⁸` there. The error
  grows with `n` at high order and large `λ`, as the unweighted score's does (status → Next).
- **Scaling.** The score scales exactly with the samples by a power of 2; the weights and `λ`
  times one factor leave it alone, up to rounding.
- **Vectors.** The generator's exact refits take the weights, and the score is `√(Σ w e² / Σ w)`
  in exact rationals, the square root in 50-digit decimals. By hand: `(0, 3, 0)`, weights
  `(1, 2, 1)`, order 1, `λ = 1`: refits `0` and `(12/5, 12/5, 6/5)` and its mirror, score
  `√738/10`; `(1, 9, 4)`, weights `(3, 0, 1)`, order 1: each scored sample is predicted by the
  other, score 3.
- **Cost.** One weighted QR and two `O(n·d²)` passes.
