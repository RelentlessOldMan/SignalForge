# ADR 0675: Total-least-squares ESPRIT

Status: accepted, 2026-12-01.

## Context

ESPRIT (ADR 0670) solves `E₁Φ ≈ E₂` by least squares, which puts all the error in `E₂`. The
total-least-squares form (Roy and Kailath, 1989) treats both halves as noisy, and ADR 0670
listed it as not built.

## Decision

- A keyword `total_least_squares=False` on `esprit_frequencies`, C# `bool totalLeastSquares =
  false` on both `Spectral.EspritFrequencies` overloads. Everything else (arguments, checks,
  output band, real-axis snap, eigensolver) is shared with the least-squares form.
- `V` holds the unit eigenvectors of the `2p × 2p` Gram matrix `[E₁ E₂]ᴴ[E₁ E₂]`, largest
  eigenvalue first; with `V₁₂` its top-right and `V₂₂` its bottom-right `p × p` blocks,
  `Φ = −V₁₂ V₂₂⁻¹`. Python uses `eigh`, C# the Hermitian solver MUSIC uses. A `Φ` that is not
  finite is `invalid_argument`, as for least squares.
- The fuzz found one record (spread `2^±1022`) where the C# QR iteration never converged:
  `Complex.Sqrt` of the subnormal `(0, −5·10⁻³²⁴)` in the Wilkinson shift returns `(0, −∞)`, and
  the NaN that follows fills the matrix. The shift's square root is now taken on the argument
  scaled by an even power of 2 and scaled back. The least-squares form shares the solver.

## Consequences

- 23 vectors: a total-least-squares copy of each ESPRIT value case, expected the same
  frequencies the samples were built from (on noise-free records both forms are exact).
- Noisy records: the two forms differ at the noise level, and neither is specified beyond what
  ADR 0670 specifies. Degenerate records (a signal subspace whose Gram matrix has rank below
  `p`) give different values in the two languages, as for least squares.
- Mutants caught: ascending eigenvector order and the wrong block in both languages, the
  sign of `V₁₂` and the unshifted rows in C#; the plain `Complex.Sqrt` fails the fuzz.
