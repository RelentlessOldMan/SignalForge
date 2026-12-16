# ADR 0921: Smoothed pseudo Wigner-Ville distribution

Status: accepted, 2026-12-16.

## Context

The lag window of the pseudo Wigner-Ville distribution (ADR 0920) removes cross terms between
components apart in time. Cross terms between components apart in frequency remain: they sit
midway in frequency and oscillate along time at the difference frequency. Smoothing each lag
along time removes them, at the cost of time resolution. With independent lag and time windows
this is the smoothed pseudo Wigner-Ville distribution, the separable-kernel member of Cohen's class
that time-frequency toolboxes offer next to the pseudo form.

## Decision

- `smoothed_pseudo_wigner_ville(samples, lag_window, time_window, nfft=None)`, C#
  `Spectral.SmoothedPseudoWignerVille(samples, lagWindow, timeWindow, nfft)`, real and complex
  samples; both windows are arrays of odd length, centred like the lag window (ADR 0920).
- The time smoothing is applied to the lag products before the DFT, row by row, and each row's
  lags keep the limit of the row they come from, `min(n′, N − 1 − n′, P, ⌊(M − 1)/2⌋)`. Rows past
  either end of the signal are left out rather than zero padded, which gives the same sum; the
  weights are not renormalized at the ends, so the result stays linear in `g`.
- Both windows are used as given. Some toolboxes scale the time window to unit sum; a caller who
  wants that divides first, and a window of `[1]` then gives the pseudo distribution bit for bit,
  which a test in each language checks.
- `wigner_ville`, `pseudo_wigner_ville` and this share one kernel, the smoothing applied only
  when a time window is given.
- Vectors from a stdlib generator: an impulse (closed form `h[P]·g[Q + n0 − n]·|a|²`), two small
  cases by hand, the rest direct double sums with `math.fsum`.

## Consequences

- With two tones `Δf` apart, a time window of ones whose length is a multiple of `1/Δf` cancels
  their cross term exactly away from the ends; a test checks that.
