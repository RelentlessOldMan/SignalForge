# ADR 0920: Pseudo Wigner-Ville distribution

Status: accepted, 2026-12-16.

## Context

The Wigner-Ville distribution (ADR 0919) puts a cross term midway between any two components. When
the components are apart in time, the cross term needs long lags, and a window on the lag removes
it at the cost of some frequency resolution. That windowed form, the pseudo Wigner-Ville
distribution, is the one most used in practice.

## Decision

- `pseudo_wigner_ville(samples, lag_window, nfft=None)`, C# `Spectral.PseudoWignerVille(samples,
  lagWindow, nfft)` for real and complex samples; the window is an array, not a name, so any
  window from `window` (symmetric) or the caller's own fits.
- Odd length `2P + 1`, the centre weight at lag 0, so the weights line up with lags without a
  convention for the half sample; an even length is `invalid_argument`.
- The window is used as given. Normalizing it to `h[P] = 1` (as some toolboxes do) would hide the
  caller's scaling and fail for a window with a zero centre.
- The lag is limited to `P` as well as by the ends and `⌊(M − 1)/2⌋`, and the real part is taken,
  so the window need not be symmetric (only its even part matters, the kernel being Hermitian); with a window of ones the result is `wigner_ville`'s,
  bit for bit, which a test in each language checks.
- Implemented by sharing one kernel with `wigner_ville`, the window applied only when given.
- Vectors from a stdlib generator: an impulse (closed form `h[P]·|a|²`), tones under windows of
  ones (closed form, the Dirichlet kernel of half-width `min(n, N − 1 − n, P)`), small cases by
  hand, the rest direct sums of the terms' real parts with `math.fsum`.

## Consequences

- Cross terms between components apart in frequency are untouched: they oscillate along time,
  and only smoothing in time (the smoothed pseudo Wigner-Ville distribution, not built) removes
  them.
