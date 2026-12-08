# ADR 0753: Weighted cross-validation solves each refit directly

Status: accepted, 2026-12-08. Supersedes the leave-one-out errors of
[ADR 0746](0746-whittaker-eilers-weighted-cv.md); keeps ADRs 0750 to 0752.

## Context

ADR 0746 took each leave-one-out error from one weighted QR. It used `(x − t)/(1 − h)`, with
`h_ii` from Takahashi's recurrence, or `(Pt)_i/(s_i²(ΣP)_ii)`, whichever cancels less, and ran a
second pass on the reversed samples for the first half.

The review of ADR 0746 found that with weights spread over many decades both forms can cancel
at once. A heavily weighted sample under a large smoothing has `h` within `10⁻⁸` of 1, while its
trend is near a polynomial. For 13 samples with every fourth weight `10⁸` and the rest `10⁻⁸`, at
order 6 and `λ = 10⁶`, the score came out 5 times too large. Random weights over `10^±8` at
`λ = 10¹⁰` were up to `2.7·10⁻²` off. The problem itself is well-conditioned: exact rational
refits are steady.

## Decision

Each refit is solved directly, still in O(n) for the whole score. The refit leaving sample `i`
out is the least-squares solution of `[S; D_d] t = [S y; 0]` without sample `i`'s row. No row
reaches both a column before `i` and a column from `i + d` on. So:

- a forward sweep of Givens rotations eliminates the columns before `i`;
- a backward sweep eliminates the columns from `i + d` on;
- each sweep leaves a triangle over the window `[i, i + d)`.

The two triangles, with the rows of the samples inside the window after `i`, are rotated into one
triangle, which gives `t_i`. The error is `y_i − t_i`.

Every step is a rotation of the rows, so each refit is a stable least-squares solve. Nothing
forms `1 − h`. The rows are scaled as in the weighted trend (ADR 0724). A zero pivot raises
"singular in doubles", as before.

The Takahashi recurrence, the second form, the reversed pass and their loss estimates are gone.
The weighted trend keeps its banded QR.

## Consequences

- Against exact rational refits, in random cases over `10^±8` weights and `λ` from `10⁻⁶` to
  `10¹⁰`, the worst error is `5·10⁻¹²` (it was `2.7·10⁻²`). With weights over `10^±2`, the new
  method is as good as the old one or better in every setting, by up to `10⁴` at order 6,
  `λ = 10¹⁰`.
- The cost is `O(n d³)`, against `O(n d²)` before. Order 6 on 20000 samples takes about twice as
  long in Python; order 2 takes the same time.
- 3 vectors from exact rationals; Python tests over five fixed spreads and six random ones; C#
  tests on the five spreads with exact values.
- Mutants 13 of 13: a missing sample row in either sweep or in the window, a missing difference
  row, a rotation's sign, the pivot row kept, the columns not put back, no back-substitution.
- The leads from ADR 0746's surviving mutants (the `res == 0` guard, four error terms) and its
  cost note referred to code that no longer exists.
