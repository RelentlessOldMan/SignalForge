# ADR 0683: Welch, spectrogram and plain multitaper PSDs scale the samples

Status: accepted, 2026-12-01. Amends the Welch PSD and spectrogram (Spectra, PSD) and
[ADR 0662](0662-adaptive-multitaper-scaled.md).

## Context

ADR 0682 left a lead: Welch's PSD of samples at `2^−600` with `fs = 2^−1000` was 0, though the
density is `2^−200`. The squared samples, `2^−1200`, underflow before the division by `fs`.
Huge samples fail the other way: samples at `2^600` with `fs = 2^1000` gave `+∞` for a density
of `2^200`. A probe of the other PSDs at those scales found:

- `welch_psd` (mean, median, every detrend) and `spectrogram`: wrong in both languages.
- `multitaper_psd` without `adaptive`: wrong in both languages. The adaptive estimate was already
  scaled by ADR 0662.
- The cross-spectral density, coherence, H1 and H2 (ADR 0655), Blackman-Tukey (ADR 0681), the
  AR PSDs (ADRs 0680 and 0682) and the harmonic F-test: already exact.
- Capon's power, in sample units squared with no `fs`, is already exact in both languages: 0
  and `+∞` where the true power is past the doubles (samples at `2^∓600`), and the same
  subnormals at `2^−530`. The probe first reported NaN there, but that came from its own
  relative error, 0/0.

## Decision

- **Welch and the spectrogram** use ADR 0655's rule. With `e` the exponent of the largest real
  or imaginary part, when `|e| > 200` the segments are of the samples times `2^−e`, and the
  density is multiplied by `2^(2e)` at the end. Below the threshold nothing changes, so every
  existing result is bit for bit the same.
- **Multitaper** scales the samples by `2^−e` for the plain estimate too, as the adaptive one
  already did, and multiplies the averaged eigenspectra by `2^(2e)`.

A density past the largest double is `+∞`, and one below the smallest is 0. Scaling by a power
of 2 commutes with rounding while everything stays normal, so a record scaled by `2^k` with a
rate scaled by `2^j` gives exactly the density times `2^(2k − j)`. Detrending, the median and its
bias, and the fold are all homogeneous, so they are unaffected.

## Consequences

- Tests in both languages check the exact scaling for the mean and median Welch PSD, linear
  detrending, the spectrogram, and both multitaper estimates, at `k = −600, −560, 560, 600` with
  matching rates, plus real samples at `2^700`. The C# test failed 21 of its 25 cases before
  the fix. The 4 that passed were the adaptive multitaper cases.
- Five vectors: Welch's median of three at `2^−600`, the zero-padded pair at `2^600`, the hand
  spectrogram (added unscaled too) at `2^−560`, and two plain multitaper cases. Each has the hand
  or stdlib value of the unscaled case times the exact power of two. All five failed before.
- A re-review found that Python's Welch PSD and spectrogram still raised NumPy's overflow
  warning when the density left the doubles below the threshold (samples at `2^150`, `fs =
  2^−1000`), though the result, `+∞`, was right. Under warnings-as-errors that became an
  exception, so the scale is now applied with overflow ignored, as `_power_rescaled` already
  did. Tests in Python (no warning) and C# (`+∞`) cover it.
- Mutation checks: never scaling, not scaling the Welch or spectrogram result back, summing the
  unscaled samples, and multitaper without the scale back or on unscaled samples each failed
  tests in both languages.
