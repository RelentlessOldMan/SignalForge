# ADR 0903: Extreme scalars whose results rounding alone decides are not specified

Status: accepted, 2026-12-16.

## Context

The extreme-scalar fuzz (each scalar argument of every vector case replaced with values such as
`±1e300`, `±1e308` and `5e-324`, Python's result taken as C#'s expected value) left a few
disagreements after ADRs 0899 to 0902 were fixed. None of them has a true answer that the
libraries miss:

- **A phase far past `2^53` radians.** `gfsk_modulate` at `modulation_index = 1e300` and
  `modified_rapp_amplifier` at `phase_scale = ±1e308` give a phase near `1e300` rad. A double
  that large is a multiple of `2π` many times over, its rounding error is far more than `2π`, so
  the phase mod `2π` is decided by rounding, and the two languages' different (both correct)
  operation orders give different points on the circle.
- **A gain past the doubles.** `color_noise` at `exponent = −1e308` scales DFT bins `k ≥ 2` by
  `k^(5e307) = +∞`. Every output but a few is `∞ − ∞`; which ones come out NaN depends on how
  each FFT combines `0·∞` in a bin's imaginary part.
- **A fit that is ill-conditioned.** `exponential_amplitudes` at `sample_rate = 1e300` puts every
  frequency within `fs/N` of the others, a case its convention already leaves unspecified.
- **Rounding noise over a tiny rate.** `gcc_phat` (delay `(lag + frac)/fs`),
  `cross_spectral_density` (an imaginary part that is 0 up to rounding) and
  `multitaper_line_removal` (a residual that is 0 up to rounding once the line is removed) at
  `fs = 5e-324` divide a rounding-sized number by `fs`. The fuzz kept the case's absolute
  tolerance instead of scaling it by `1/fs`, so these are artifacts of the fuzz, not
  disagreements.

- **A value that is 0 up to rounding** (a second fuzz round, of the integer arguments).
  `timing_offset` at a `samples_per_symbol` that does not match the signal sums to `|S| ≈ 1e−14`
  against a total of 48, so its angle is rounding noise; `coherence` with one segment of
  `[1, 1, 1]` has `Sxx = 0` at bin 1 exactly, which NumPy's FFT gives as 0 (NaN) and C#'s as
  about `1e−16` (coherence 1).
- **The same, on degenerate data** (a third round: every array cut to 0–3 values, or set to all
  zeros, all equal, or alternating ±1). `real_cepstrum` and `minimum_phase` of `[1, −1]` at an
  `nfft` of 5, 6 or 65 have a DC bin that is 0 exactly; NumPy's FFT gives 0 (`invalid_argument`)
  and C#'s a rounding residue (a result). Subspace methods and Prony's method on a constant or
  alternating signal have rank below the number of signals; `timing_offset`, `gcc_phat` and the
  phase noise measures take angles and logs of residues.

## Decision

The general rule is written in the conventions (Arguments): where a result is decided by rounding
alone (a phase whose magnitude is past `2^53` radians, a gain past the doubles combined with
others into `∞ − ∞`, the angle of a sum that is 0 up to rounding, or a branch on whether such a
value is exactly 0), it is not specified beyond being what IEEE arithmetic gives in each
language, and cross-language checks do not compare it. Nothing in the code changes.

## Consequences

- Fuzz rounds skip these classes, and a fuzz that changes a sample rate scales absolute
  tolerances on results proportional to `1/fs`.
