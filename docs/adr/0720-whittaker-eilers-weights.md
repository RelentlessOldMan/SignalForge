# ADR 0720: Whittaker–Eilers weights

Status: accepted, 2026-12-03. The computation, the pivot rule and the accuracy limitation are
replaced by [ADR 0721](0721-whittaker-eilers-weights-qr.md), a least-squares QR solve.

## Context

The Whittaker–Eilers smoother (ADR 0715) treats every sample alike. Eilers (2003) gives it
weights, so a sample can count more or less, and a weight of 0 marks a missing sample whose trend
is filled in from its neighbours. The cycle form ADRs 0710 and 0715 solve needs `W⁻¹`, which a
gap does not have.

## Decision

- **The API.**
  - Python: `whittaker_eilers(samples, smoothing, *, order=2, weights=None)`.
  - C#: an overload `Dsp.WhittakerEilers(samples, smoothing, weights, order = 2)`; the
    unweighted overload is unchanged.
  - Without weights the computation is ADR 0715's, to the bit.
- **The value.** The trend `t` minimises `Σ w[i](x[i] − t[i])² + λ Σ ((D_d t)[i])²`, so
  `(W + λD_dᵀD_d)t = Wx`, with `W` the diagonal of the weights. A gap's sample is ignored.
- **The computation.**
  - The samples are scaled by `2^−e` as in ADR 0710.
  - `D_dᵀD_d` is built row by row as exact integer sums of products of the difference
    coefficients; it is banded with `d` subdiagonals, Toeplitz except near the ends.
  - For `λ ≤ 1` the system solved is `(W + λD_dᵀD_d)t = Wy`. For `λ > 1` it is
    `(W/λ + D_dᵀD_d)t = (W/λ)y`, each `w/λ` rounded once, so the band entries stay below
    `C(2d, d)` plus the weights.
  - It is solved by the same banded `LDLᵀ` code as the unweighted form, now one helper in each
    language.
- **The rules.**
  - The weights are real, finite and at least 0, one per sample.
  - With `n > d` and `λ > 0`, at least `d` weights must be above 0. Otherwise `W` is not
    definite on the polynomials of degree below `d`, which `D_d` removes, so the trend is not
    unique.
  - With `n ≤ d`, `λ = 0` or all samples 0, the samples are returned whatever the weights: a
    minimiser, though not the only one where a weight is 0.
  - A gap's sample must still be finite.
  - A pivot of the factorisation not above 0 raises `ValueError` (C#: `ArgumentException`):
    the weights are lost against `λD_dᵀD_d` in doubles, as with weights of `10⁻²⁰⁰` at `λ = 1`
    or weights of 1 at `λ = 10³⁰⁰`. Found by the re-review, where Python raised
    `ZeroDivisionError` and C# returned NaN. The unweighted form keeps no such check, as its
    matrix `I/λ + D_dD_dᵀ` always has the `I/λ` and was not changed.

## Consequences

- **Accuracy.** Against exact rational solves at `n = 8` to `30`, orders 1 to 4,
  `λ = 10⁻³` to `10⁴`, about 30% of the weights 0 and the rest uniform on `[0, 2)`: within
  `6.5·10⁻¹¹` of the samples' size. Long gaps worsen the conditioning: the trend across a gap is
  an extrapolated polynomial.
- **Limitation: large smoothing against the weights.** The direct system's condition number
  grows with `λ/w`, unlike the cycle form, which keeps `λ` out of the matrix's scale. With
  weights of 1, 3 of 20 samples gaps, the error against exact solves:

  | order | `λ = 10⁴` | `λ = 10⁸` | `λ = 10¹²` | `λ = 10¹⁵` |
  |---|---|---|---|---|
  | 1 | `4·10⁻¹⁵` | `2·10⁻¹¹` | `2·10⁻⁷` | `2·10⁻⁴` |
  | 2 | `3·10⁻¹³` | `3·10⁻⁹` | `2·10⁻⁵` | `7·10⁻³` |
  | 3 | `2·10⁻¹²` | `8·10⁻⁹` | `7·10⁻⁴` | `15` |

  From `λ = 10¹⁶` it raises. Not fixed: a backward-stable least-squares solve of
  `[√W; √λ D_d]` (by banded QR) would avoid squaring the condition number, and is a lead.
- **Not exact for polynomials.** The direct solve does not cancel `D_d` exactly as the cycle
  form does, so a line through order 2 comes back to rounding (`7·10⁻¹²` relative at
  `λ = 10⁴`), not to the bit.
- **Unit weights** give the unweighted trend to rounding, not to the bit, as the two forms
  round differently.
- **Scaling.** Scaling the samples by a power of 2 scales the trend exactly. Scaling the weights
  by `c` is the same as dividing `λ` by `c`.
- **Vectors.** The generator builds `W + λD_dᵀD_d` directly and solves it in exact rational
  arithmetic. One case is checked by hand: `x = (0, 5, 1)`, `w = (1, 0, 1)`, `d = 1`, `λ = 1` give
  `t = (1, 2, 3)/4`.
- **Cost.** `O(n·d²)`, as before.
- **Not built.** A smoothing chosen by cross-validation; NaN samples as gaps.
