# ADR 0672: Correlation eigenvalues

Status: accepted, 2026-12-01.

## Context

MUSIC (ADR 0664) and ESPRIT (ADR 0670) need the signal count `p`. The usual way to choose it is
to look at the eigenvalues of the snapshot correlation matrix: `p` large values over a floor of
noise, or a criterion such as MDL or AIC on them. Both ADRs listed the eigenvalues as not built.

## Decision

- `correlation_eigenvalues(samples, order, *, forward_backward=False)`, C#
  `Spectral.CorrelationEigenvalues`: the eigenvalues of the same `R` as MUSIC and ESPRIT,
  largest first, the order MDL and AIC read them in.
- In sample units squared, not divided by the number of snapshots: `R` is already defined that
  way, and the sum is then `trace R`. A caller who wants a per-snapshot power divides by
  `N − m + 1`.
- `R` is formed from the samples divided by `2^e`, as for MUSIC, and the eigenvalues are
  multiplied back by `4^e`. An eigenvalue that overflows is `invalid_argument`, not `inf`.
- No sample rate and no signal count: neither changes the eigenvalues.
- Not built here: MDL and AIC themselves. They are a few lines on these values, but need their
  own conventions (the number of snapshots to use with forward-backward is not settled in the
  literature), so they are a separate slice.

## Consequences

- 19 vectors (`correlation_eigenvalues.json`), from closed forms: impulses (`R = I` or a
  diagonal), one exponential (`K·m·|a|²`), two exponentials with orthogonal steering vectors and
  no cross terms, a real cosine, `2 × 2` matrices written out by hand, `2^±500` scaling, and the
  overflow and argument errors.
- The smallest values carry rounding of order `eps·λ_max` and are not specified; NumPy's
  `eigvalsh` and the C# Jacobi solver differ there. A parity probe of 300 random records
  (magnitudes `2^±300`, 20% zeros, real and complex, both forms) agrees within `10⁻¹²·λ_max`.
