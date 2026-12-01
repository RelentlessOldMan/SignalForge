# ADR 0677: Eigenvector pseudospectrum

Status: accepted, 2026-12-01.

## Context

MUSIC (ADR 0664) weights every noise eigenvector equally. Johnson's eigenvector method (EV, 1982)
weights each by the reciprocal of its eigenvalue, so directions where the noise estimate is
weakest count most and spurious peaks shrink. It is the fourth member of the subspace family
next to MUSIC, min-norm (ADR 0676) and ESPRIT.

## Decision

- `eigenvector_pseudospectrum`, C# `Spectral.EigenvectorPseudospectrum`, with MUSIC's
  arguments, checks, snapshots, scaling and steering vectors.
- The value is `1 / Σ_k |e(f)ᴴ v_k|²/λ_k` over the `m − p` smallest eigenvalues, with `λ_k` in
  the units of `correlation_eigenvalues` (ADR 0672), so the value is in sample units squared
  and scales with the square of the samples. MUSIC's value is dimensionless; this one is not,
  because the weights carry the scale. `Σ v_k v_kᴴ/λ_k` does not depend on the basis the
  eigensolver picks within an eigenspace, so neither does the value.
- A smallest noise eigenvalue that is not positive is `invalid_argument`: the weight `1/λ` is
  undefined, and a noise-free record of fewer than `m − p` exponentials has noise eigenvalues
  that are 0 up to rounding, of either sign.
- Computed from the scaled samples (divided by `2^e`) as `λ_min / Σ_k |e(f)ᴴ v_k|²(λ_min/λ_k)`,
  each ratio in `(0, 1]`, then multiplied by `4^e`. The plain form `1/Σ |e(f)ᴴ v_k|²/λ_k`
  gives 0 whenever a noise eigenvalue is subnormal, since `1/λ_k` overflows: `x = (1, 0,
  2^−530)`, `m = 2`, `R = diag(1, 2^−1060)`, is a vector. Splitting the quotient into mantissa
  and exponent before the `4^e` was considered and rejected: the quotient overflows only when
  the sum is below `λ_min/2^1024`, an exact null, and no record was found where it changes a
  value. A value that overflows is `+inf`, as a peak is.

## Consequences

- 26 vectors: `R` formed from the samples and its eigenpairs from cyclic Jacobi rotations on
  the real `2m × 2m` embedding of `R`, in a stdlib generator; the `m = 2` cases checked against
  the closed forms from `R = [[2, 1], [1, 1]]` and `[[3, 2], [2, 3]]`; the same record times
  `2^±300` (values times `2^±600`) and times `2^520` (every value `+inf`); the subnormal
  eigenvalue above; two `invalid_argument` records whose noise eigenvalues are 0 exactly (`R` diagonal).
- A smallest noise eigenvalue within rounding of 0 is not specified.
