# ADR 0721: Whittaker–Eilers weights by least-squares QR

Status: accepted, 2026-12-03. Replaces the computation and the pivot rule of ADR 0720. Its
re-review's corrections (the cost, the bound's wording, the accuracy at orders 5 and 6, a
limitation for subnormal `√(w/λ)`) are in [ADR 0723](0723-whittaker-eilers-weights-review.md).

## Context

ADR 0720 solved the weighted Whittaker–Eilers system `(W + λD_dᵀD_d)t = Wx` as normal equations
by banded `LDLᵀ`. Forming `W + λD_dᵀD_d` squares the conditioning, so the error grew with `λ/w`:
`2·10⁻⁵` at order 2 and `λ = 10¹²`, 15 at order 3 and `λ = 10¹⁵`, and from `λ = 10¹⁶` the
matrix was singular in doubles and the call raised. Its re-review recorded this as a limitation,
with a banded QR least-squares solve as the lead.

## Decision

- **The value** is ADR 0720's, and so is the API.
- **The computation.**
  - `t` is the least-squares solution of `[S; D_d]t = [Sy; 0]`, `S = diag(√(w[i]/λ))`, whose
    normal equations are `(W/λ + D_dᵀD_d)t = (W/λ)y`, ADR 0720's system. The samples are scaled
    by `2^−e` as before.
  - `√(w/λ)` is formed from the mantissas' quotient and half the exponents' difference, without
    `w/λ`, which underflows for weights of `10⁻²⁰⁰` at `λ = 10³⁰⁰`.
  - The rows are taken in the order `D_d` row `j`, then `S` row `j`, for `j = 0, …, n − 1`, and
    rotated into a banded upper triangle `R` with `d` superdiagonals by Givens rotations. A row
    reaching a column whose row of `R` is still empty becomes that row, negated if its lead is
    below 0; otherwise it is rotated with that row, `ρ = m√((a/m)² + (g/m)²)`, `m = max(a, |g|)`,
    and moves on to the next column. Zero rows of `S` are skipped.
  - Back substitution in `R` gives `t`. The banded `LDLᵀ` is again used only by the unweighted
    form, which did not change.
- **The rules.**
  - ADR 0720's rules, except that a pivot not above 0 no longer exists to raise.
  - `√(w/λ)` above `2¹⁰⁰⁰` raises `ValueError` (C#: `ArgumentException`): `w/λ` above about
    `2²⁰⁰⁰`, only reachable with `λ` below about `10⁻²⁹⁴` against weights near the largest
    doubles. The bound keeps the rotations' sums finite.
  - A column of `R` left empty raises "singular". With at least `d` weights above 0 the system is
    nonsingular and `√(w/λ)` never rounds to 0, so this is a guard that no test reaches.

## Consequences

- **Accuracy.** With weights of 1, 3 of 20 samples gaps, the error against exact rational
  solves (ADR 0720 measured `2·10⁻⁷` to 15 over the same range):

  | order | `λ = 10⁴` | `λ = 10⁸` | `λ = 10¹²` | `λ = 10¹⁵` | `λ = 10³⁰⁰` |
  |---|---|---|---|---|---|
  | 1 | `2·10⁻¹⁷` | `9·10⁻¹⁸` | `7·10⁻¹⁸` | `4·10⁻¹⁸` | `7·10⁻¹⁸` |
  | 2 | `9·10⁻¹⁶` | `3·10⁻¹⁵` | `2·10⁻¹⁵` | `3·10⁻¹⁵` | `10⁻¹⁵` |
  | 3 | `9·10⁻¹⁵` | `3·10⁻¹⁴` | `4·10⁻¹⁴` | `5·10⁻¹⁴` | `8·10⁻¹⁵` |
  | 4 | `2·10⁻¹⁴` | `7·10⁻¹⁴` | `3·10⁻¹³` | `2·10⁻¹³` | `3·10⁻¹³` |

  Over 120 random cases (`n = 8` to `30`, orders 1 to 4, `λ = 10⁻³` to `10¹²`, 30% gaps, other
  weights uniform on `[0, 2)`) the worst is `1.1·10⁻¹²` of the samples' size, against ADR 0720's
  `6.5·10⁻¹¹`. The error no longer grows with `λ/w`: as `λ/w → ∞` the trend goes to the
  least-squares polynomial of degree below `d` through the weighted samples, and the solve gets
  it.
- **No more singular raises.** The cases ADR 0720's re-review made raise (weights of `10⁻²⁰⁰` at
  `λ = 1`, weights of 1 at `λ = 10³⁰⁰`) now return the trend; the vector `weights_lost` became
  `weighted_tiny_weights`, with an exact expected value.
- **Polynomials.** A line through order 2 comes back to `3·10⁻¹⁵` relative at `λ = 10⁴`
  (ADR 0720: `7·10⁻¹²`), still not to the bit.
- **Unit weights** give the unweighted trend to rounding (`2·10⁻¹⁵` at `λ = 50`).
- **Cost.** Stated here as `O(n·d²)`, but as built each row ran on to the last column, so the
  cost was `O(n²·d)`; fixed by ADR 0723.
- **Vectors.** Three cases added from exact rational solves (`λ/w = 10³⁰⁰` with two weights,
  weights of `10⁻²⁰⁰`, order 4 at `λ = 10¹²`), one error case (`weights_too_large`), one removed
  (`weights_lost`).
