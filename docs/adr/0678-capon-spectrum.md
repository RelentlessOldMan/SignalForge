# ADR 0678: Capon spectrum

Status: accepted, 2026-12-01.

## Context

The subspace family (MUSIC, min-norm, the eigenvector method, ESPRIT) gives pseudospectra or
frequencies, not power. Capon's minimum-variance estimate (1969) is the usual high-resolution
estimator that keeps power units: at each frequency, the output power of the length-`m` filter
that passes `e(f)` with gain 1 and minimizes its output power, `1 / (e(f)ᴴ R̂⁻¹ e(f))`.

## Decision

- `capon_spectrum`, C# `Spectral.CaponSpectrum`, with MUSIC's samples, rate, frequencies,
  order and forward-backward option, and no signal count.
- `R̂` is the mean snapshot correlation, MUSIC's `R` divided by `K = N − m + 1` (`2K` with
  forward-backward), so the value is a power in sample units squared: `|A|² + σ²/m` at a tone of
  amplitude `A` in white noise of power `σ²`, and `σ²/m` in white noise alone. The value is not
  a density: dividing by a bandwidth (`fs/m` is usual) is left to the caller, since texts differ
  on which one.
- Computed through the eigenpairs MUSIC already uses, `R̂⁻¹ = Σ v_k v_kᴴ/λ̂_k`, with the
  eigenvector method's weights `λ_min/λ_k` (ADR 0677) and scaling, rather than by solving a
  system: one routine, and `R` is never formed unscaled.
- Fewer than `m` snapshots (`K < m`, or `2K < m` with forward-backward) is `invalid_argument`,
  checked by count: such an `R` is singular, but its smallest eigenvalue comes out within
  rounding of 0 with either sign, so the eigenvalue check alone would not decide it. Any other
  `R` whose smallest eigenvalue is not positive is `invalid_argument` too.
- The order is at least 2, as for the rest of the family (at `m = 1` the value would be the mean
  power at every frequency).

## Consequences

- Vectors from a stdlib generator that forms `R̂` and solves with its complex Cholesky
  factor, independent of the eigensolvers; closed forms checked there: an impulse in the
  middle of `2m − 1` samples (`R̂ = I/m`, value `1/m²`) and `m = 2` by hand.
- A smallest eigenvalue within rounding of 0 is not specified.
