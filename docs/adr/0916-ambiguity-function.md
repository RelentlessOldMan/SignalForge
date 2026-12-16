# ADR 0916: Ambiguity function

Status: accepted, 2026-12-16.

## Context

A radar or sonar designer judges a waveform by its ambiguity function: how a matched filter
responds to an echo that is both delayed and Doppler shifted. Cross-correlation gives the
zero-Doppler cut only. Barker codes (ADR 0913) and chirps are the usual subjects.

## Decision

- `ambiguity_function(samples, frequencies)` in `dsp`, C#
  `Dsp.AmbiguityFunction(ReadOnlySpan<Complex> or ReadOnlySpan<double>, ReadOnlySpan<double>)`.
- `A[f, k] = Σ_n x[n+k]·exp(j2πf(n+k))·conj x[n]`: the Doppler shift is on the echo, in cycles per
  sample, with phase zero at the signal's first sample. Each row is exactly
  `cross_correlation(shifted, x)`, so the lag layout (`−(N−1) … N−1`, lag 0 at `N − 1`) and the
  overflow-safe scaling (ADR 0832) are reused, not redefined.
- The caller picks the Doppler grid; no default grid, no normalization, no magnitude. The result is
  the complex sum, so phase is kept and `abs` gives the usual plot. Always complex.
- The phase `f·n` is reduced to `[0, 1)` turns before multiplying by 2π, so large Doppler or long
  signals keep their accuracy and `f` and `f + 1` give the same row to rounding.
- Checked in the order samples, frequencies; every failure is `invalid_argument`.
- Direct `O(F·N²)`. An FFT over Doppler for a uniform grid is left for later.
- Vectors from a stdlib generator: a constant pulse against the closed-form geometric sum, a Barker
  13 code and a complex signal against direct `fsum` sums.

## Consequences

- `|A[f, k]| ≤ |A[0, 0]|`, the energy, and `|A[−f, −k]| = |A[f, k]|`.
- The wideband (scale) ambiguity function and the periodic (cyclic) one are not built.
