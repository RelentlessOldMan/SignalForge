# ADR 0918: Spectral kurtosis

Status: accepted, 2026-12-16.

## Context

The PSD shows where the power is, not how it arrives. Spectral kurtosis tells a steady tone, Gaussian
noise and bursts apart in each bin: it is the standard detector for bearing faults and other
transients in machine monitoring, and for radio-frequency interference in radio astronomy. The
library had the Welch segments and the per-spectrum shape statistics (ADR 0126), but nothing that
looks at how one bin's power varies across segments.

## Decision

- `spectral_kurtosis(samples, sample_rate, *, nperseg, noverlap, window, beta, detrend, nfft)`,
  C# `Spectral.SpectralKurtosis` with real and complex overloads, the segment options of
  `coherence` and the `welch_psd` defaults.
- `SK[k] = S·Σ|X_s[k]|⁴ / (Σ|X_s[k]|²)² − 2`, Antoni's estimator from the segment transforms. It is
  not bias-corrected: the corrected form `(S + 1)/(S − 1)·(…) − 2` is undefined for one segment and
  differs only by a factor that tends to 1; a caller who wants it can apply it from
  `num_segments`.
- The `− 2` makes complex Gaussian noise 0. A real Gaussian bin at DC or Nyquist is itself real, so
  its kurtosis is 1 there; that is documented, not patched, since the formula is the one in use.
- One-sided bins for real input and every bin in shifted order for complex input, like the
  coherence (ADR 0197), and the same result shape, `SpectralKurtosis(frequencies, values,
  num_segments)`.
- NaN where a bin has no power, as the coherence does.
- The samples are checked for finiteness before anything else, then scaled by a power of two past
  ±200 (ADR 0655) so `|X|⁴` neither overflows nor underflows; the ratio needs no scaling back.
- Vectors from a stdlib generator: impulses worked by hand (an impulse gives the same `|X|` in every
  bin), the rest a direct DFT of each segment summed with `math.fsum`, with signals scaled by 2^700
  and 2^−700 expecting the unscaled values.

## Consequences

- The kurtogram (SK over many segment lengths) is a loop over this function.
- 2-D samples are rejected in Python; C# takes only 1-D spans, so that check has no vector.
