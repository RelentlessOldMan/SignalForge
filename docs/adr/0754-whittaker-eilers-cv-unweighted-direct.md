# ADR 0754: Unweighted cross-validation solves each refit directly

Status: accepted, 2026-12-08. Supersedes the computation of
[ADR 0726](0726-whittaker-eilers-cross-validation.md) and the lowering of
[ADR 0751](0751-whittaker-eilers-cv-smoothing-floor.md); keeps the score of each.

## Context

The unweighted score took each leave-one-out error as `(D_dᵀz)_i / (D_dᵀZD_d)_ii`, with `Z`
within the band from Takahashi's recurrence. The status list recorded, after ADR 0731, that
`1 − h_ii = Σ D·D·Z` cancels terms of `Z`'s size, and that `‖Z‖` grows as `n^2d`. No linear
stable route was known then.

ADR 0753 then found one for the weighted score: each refit is solved directly by Givens
rotations, in `O(n d³)`. With every weight 1 it is the unweighted score. Against exact rational
refits (n = 40 to 200, orders 1 to 6):

| Case | Recurrence | Direct |
|---|---|---|
| n = 60, order 6, `λ = 10¹²` | `1.1·10⁻⁶` | `3.6·10⁻¹³` |
| n = 60, order 3, `λ = 10¹⁴` | `1.8·10⁻¹¹` | `1.6·10⁻¹⁴` |
| n = 200, order 3, `λ = 10³⁰⁰` (the polynomial limit) | `2.9·10⁻⁸` | `1.7·10⁻¹³` |

The direct route was as good or better in every case measured.

## Decision

The unweighted score is the weighted score with every weight 1, solved as in ADR 0753. The
recurrence's code is removed from both languages; the banded `LDLᵀ` stays for the trend.

ADR 0751 lowered a smoothing above `2⁶⁰⁰` times the largest weight, because the recurrence
overflowed there. With the recurrence gone, its mutants survived. Over 450 settings (n = 8 to
40, orders 1 to 6, weights `5·10⁻³²⁴` to `1.7·10³⁰⁸`, `λ` from `10⁻³⁰⁰` to the largest double),
the scores without it stay within `2·10⁻¹³` of those with it. Where the exact polynomial limit
applies, both are within `2·10⁻¹³` of it. The same 18 settings raise either way (weights
`1.7·10³⁰⁸` against `λ = 10⁻³⁰⁰`). So the lowering is removed too; ADR 0751's vectors stay.

## Consequences

- At order 6 the score is accurate to about `10⁻¹²` where it was off by up to `10⁻⁶`. The
  vectors' loosened tolerance for orders 5 and 6 at `λ = 10⁶` (`10⁻⁸`) is back to the default.
- The cost is `O(n d³)` where it was `O(n d²)`. In Python, 10000 samples take about 0.5 s at
  order 2 (0.08 s before) and 4.5 s at order 6 (0.27 s before). The cost tests now use 50000
  samples in Python (200000 at order 3 took about 20 s against its 30 s limit) and 200000 in C#
  (10⁶ overran its 10 s limit in a full parallel build).
- 3 vectors from exact rational refits at n = 30 and 40. The recurrence fails two of them in
  both languages. Tests in both languages at the polynomial limit, against exact rational
  polynomial fits, for `λ` up to the largest double.
- The vector generator's exact solve keeps to the band, so it still runs in seconds.
- Mutants: every weight 2 instead of 1, killed in both languages. Removing the lowering survived
  in both, which is why it was removed.
