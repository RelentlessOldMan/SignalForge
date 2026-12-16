# ADR 0919: Wigner-Ville distribution

Status: accepted, 2026-12-16.

## Context

The spectrogram (ADR 0013) and the STFT (ADR 0684) trade time resolution against frequency
resolution through the segment length. The Wigner-Ville distribution does not: a linear chirp
concentrates on its instantaneous frequency exactly, at the cost of cross terms between components.
It is the base of Cohen's class and a standard tool for chirps and radar pulses, and it pairs with
the ambiguity function (ADR 0916): in continuous time each is a two-dimensional Fourier transform
of the other.

## Decision

- `wigner_ville(samples, nfft=None)`, C# `Spectral.WignerVille` with real and complex overloads,
  returning `N` rows of `M = nfft` real values (default `M = N`).
- The discrete form with the lag symmetric about each sample, `x[n+m]·conj(x[n−m])`, as in the
  common time-frequency toolboxes: integer lags only, so bin `k` is at `k/(2M)` cycles per sample.
  The alternative of half-sample lags or an interpolated signal would put bin `k` at `k/M` but
  needs resampling first; the half-scale axis is documented instead.
- The lag stops at `min(n, N − 1 − n)` (no zero padding beyond the ends, so nothing is invented)
  and at `⌊(M − 1)/2⌋`, so lags `m` and `m − M` never fold onto one bin and the kernel stays
  Hermitian on the DFT circle; the real part of the DFT is then exact up to rounding.
- No lag window and no smoothing: the pseudo and smoothed pseudo Wigner-Ville distributions are a
  window on this kernel, left for later. No frequency axis is returned; the documented
  `k·fs/(2M)` is enough, and there is no sample rate argument.
- Real samples are taken as they are, not converted to the analytic signal: the caller chooses,
  and `analytic_signal` exists. The aliasing of real input is documented.
- No power-of-two scaling of the samples, as for the ambiguity function: the result is a sum of
  products, so it overflows only where the true values would.
- Vectors from a stdlib generator: an impulse (closed form, one row of `|a|²`), complex tones at
  `2f = k0/M` (closed form, the Dirichlet kernel), small cases by hand, the rest direct sums
  added with `math.fsum`.

## Consequences

- Cross terms appear midway between any two components; that is the distribution, not a defect.
- A 2-D Python input is rejected; C# takes only 1-D spans, so that check has no vector.
