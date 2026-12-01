# ADR 0679: Exponential amplitudes

Status: accepted, 2026-12-01.

## Context

ESPRIT and root-MUSIC give frequencies but no amplitudes or phases. With the frequencies known,
the amplitudes are a linear least-squares problem: the samples against the columns
`e^(2πi f_k n/fs)`. This completes a parametric fit of a sum of exponentials.

## Decision

- `exponential_amplitudes(samples, sample_rate, frequencies)`, C# `Spectral.ExponentialAmplitudes`,
  complex amplitudes in the order of the frequencies, for real and complex samples.
- Time 0 is the first sample, so a phase is the phase at sample 0. Each column is built with
  MUSIC's exact reduced phase (ADR 0665), so frequencies far above `fs` behave as their aliases.
- The samples are divided by a power of 2 before the fit and the amplitudes multiplied back.
- Python solves with `numpy.linalg.lstsq`, C# with Householder QR: both are backward stable, so
  they agree to rounding times the condition number. No regularization: an ill-conditioned fit
  (frequencies closer than about `fs/N`) is not specified, rather than biased toward small
  amplitudes.
- Exact aliases (equal remainders `fmod(f, fs)`, or remainders `fs` apart) give equal columns, a
  singular fit, and are `invalid_argument`, checked on the remainders so that both languages
  decide alike. Fewer samples than frequencies is `invalid_argument` too.

## Consequences

- Vectors from a stdlib generator that solves the normal equations by complex Cholesky (a
  different method from either language), with the closed forms: noiseless sums of exponentials
  give their own amplitudes, and frequencies on DFT bins `k fs/N` give the DFT coefficients
  divided by `N`.
- Amplitudes that overflow when multiplied back are not specified.
