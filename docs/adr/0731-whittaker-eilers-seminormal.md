# ADR 0731: Whittaker–Eilers above λ = 1 by seminormal equations

Status: accepted, 2026-12-07. Amends [ADR 0710](0710-hodrick-prescott.md) and
[ADR 0715](0715-whittaker-eilers.md).

## Context

The unweighted trend is `t = y − D_dᵀz` with `(I/λ + D_dD_dᵀ)z = D_dy` for `λ > 1`, solved by
banded `LDLᵀ` of the formed matrix. Forming it adds `1/λ` to entries up to `C(2d, d)`, so the
digits of `I/λ` that fix `z` along the smooth directions, where `D_dD_dᵀ` is nearly singular,
are rounded away as `λ` grows. Against exact rational solves, on noisy sine data, the error as a
fraction of the samples' scale was `3.7·10⁻¹⁰` at `n = 400`, `λ = 10¹²`, order 2;
`4.6·10⁻⁸` at `n = 2000`; `8.6·10⁻⁷` at `n = 120`, `λ = 10¹²`, order 4; and `4.4·10⁻⁴` at
order 6. Status listed it as not built (Hodrick–Prescott at long lengths and large `λ`).

The weighted form's rotations (ADR 0721), given unit weights, were 10³ to 10⁴ times more
accurate, but no longer returned a polynomial below the order exactly (off by `2·10⁻¹⁵`, where
`D_dy = 0` had made `z = 0`), and were 4 times slower in Python and C#.

## Decision

- For `λ > 1` the system is solved as `RᵀRz = D_dy`, where `R` is the banded triangle of the
  least-squares matrix `[D_dᵀ; I/√λ]`, whose `RᵀR` is `D_dD_dᵀ + I/λ`. `R` comes from Givens
  rotations of row `j` of `D_dᵀ` and then, once every row reaching column `j − d` is in, row
  `j − d` of `I/√λ`; each row is rotated down from its first column. A rotation of `(a, g)`
  takes `ρ = μ√((a/μ)² + (g/μ)²)`, `μ = max(|a|, |g|)`, cosine `a/ρ` and sine `g/ρ`; it
  needs no guard against subnormal factors, since `1/√λ ≥ 7.4·10⁻¹⁵⁵` and the entries of
  `D_dᵀ` are integers. Then `Rᵀw = D_dy` forward and `Rz = w` back.
- `R` keeps the `1/√λ` rows' digits, which the formed matrix loses; the right-hand side is
  `D_dy` as before, so a polynomial below the order still gives `z = 0` and comes back exactly.
- `λ ≤ 1` keeps the banded `LDLᵀ` of `I + λD_dD_dᵀ`, which is well conditioned there and exact
  for `λ` below the rounding of 1.
- Python and C# do the same operations in the same order.

## Consequences

- **Accuracy.** Against exact solves, on the same kind of data: `5.2·10⁻¹³` at `n = 400`,
  `λ = 10¹²`, order 2; `3.4·10⁻¹²` at `n = 2000`; `5.6·10⁻¹²` at order 4, `n = 120`; `2.3·10⁻¹⁰`
  at order 6, `n = 120`, `λ = 10¹²`; `5.4·10⁻¹⁴` at `λ = 1.7·10³⁰⁸` (measured again on
  2026-12-07: `5.1·10⁻¹⁴` at `n = 60`, `1.2·10⁻¹³` at `n = 300`, order 2). The error still grows
  with `λ`, `n` and the order, much more slowly: order 6 at `n = 120`, `λ = 10⁸`, keeps about 11
  digits.
- **Speed.** Python `n = 10⁵`, `λ = 10⁶`: 0.47 s to 1.1 s at order 2, 0.82 s to 3.3 s at
  order 6. The weighted rotations took 1.8 s and 7.2 s.
- **Parity.** Python and C# agree to the bit on 1500 random cases (orders 1 to 6, `λ` from
  `10⁻³` to `1.7·10³⁰⁸`, scales `2^±1000` and subnormal).
- **Vectors.** `whittaker_eilers.long_large_lam` (`n = 300`, `λ = 10¹²`, order 2, to `10⁻¹¹`)
  and `sixth_order_large_lam` (`n = 120`, `λ = 10⁸`, to `10⁻⁹`), and
  `hodrick_prescott.long_large_smoothing` (`n = 400`, `λ = 10¹²`, to `10⁻¹¹`), from the exact
  generators; `max_order` tightened from `10⁻¹⁰` to `10⁻¹²` absolute. All four failed in both
  languages before. Added after the review of 2026-12-07, which found the `I/√λ` rows could be
  dropped from `λ = 10¹³` unnoticed: `long_huger_lam` (`n = 300`, `λ = 10¹⁴`, to `10⁻¹¹`; the
  rows move the trend `4.5·10⁻⁹` there), `fourth_order_huge_lam` (`n = 120`, `λ = 10¹³`, to
  `10⁻⁹`; `3.5·10⁻⁴`) and `largest_lam` (`n = 60`, `λ = 1.7·10³⁰⁸`, to `10⁻¹²`).
- **Mutants.** Six in each language (a rotation without `g`, a sign in the substitution or the
  rotation, `1/λ` for `1/√λ`, a missing `I/√λ` row, and the formed form kept up to `λ = 10⁶`):
  all killed.
- Cross-validation (ADR 0726) still factors the formed matrix, and orders above 6 are still
  refused (ADR 0715, whose order-8 figure came from the formed matrix); both are in Next.
