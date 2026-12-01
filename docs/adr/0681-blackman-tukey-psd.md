# ADR 0681: Blackman-Tukey PSD

Status: accepted, 2026-12-01. It is the correlogram estimator, beside Welch's averaged
periodogram (the Welch PSD), with the `SpectralDensity` result shape.

## Context

Blackman and Tukey (1958) estimate the PSD as the transform of the sample autocorrelation, with a
lag window applied first. The lag window trades variance for resolution. Its spectral window
smooths the periodogram. Welch averages periodograms instead.

## Decision

- **The API.**
  - Python: `blackman_tukey_psd(samples, sample_rate, max_lag, *, window="hann", beta=None,
    nfft=None, one_sided=None)` in `spectral`.
  - C#: `Spectral.BlackmanTukeyPsd`, with a real overload (`oneSided = true`) and a `Complex`
    overload (two-sided).
  - The window is one of the named windows (`kaiser` takes `beta`). It is used symmetric, with
    length `2L + 1`, so lag 0 sits at its center. The default `hann` is Tukey's "hanning".
- **The estimate.**
  - `r_l` is the biased autocorrelation, as `autocorrelation` (`1/N`, no mean removal), for
    lags `0 … L`, with `r_−l = r_l*`.
  - `P_k = Re Σ_{|l| ≤ L} w_l r_l e^(−2πi lk/M) / fs`. The sum is Hermitian, so the imaginary
    part is rounding and is dropped.
  - It is folded as Welch.
- **Bins.** `nfft ≥ 2L + 1` so that no lags wrap around. It defaults to `2L + 1`.
- **Fields.**
  - `nperseg = N` and `num_segments = 1`.
  - `bin_width = fs/M`.
  - `enbw_hz = fs·w_0/Σ w_l`, the equivalent width of the spectral window, its area `w_0`
    divided by its peak `Σ w_l/fs`.
- **Scaling.** As in ADR 0680, the samples are divided by `2^e` and the density multiplied back
  by `4^e`. All-zero samples give an all-zero density, as Welch's.
- **Negative values.** They are kept. A lag window whose transform has negative lobes (most of
  them) can give negative values. Clipping would bias the estimate and hide the cause.

## Consequences

- **Vectors.** They come from a stdlib transcription:
  - the autocorrelation as plain sums;
  - the window from its cosine-sum definition (Kaiser through a series for `I0`);
  - the DFT with `cmath`.
- **Closed forms.**
  - An impulse gives `r = [1/N, 0, …]`, so the density is flat at `w_0/(N·fs)`.
  - The rectangular window with `L = N − 1` and `M = 2N − 1` gives `|X_k|²/(N·fs)` on the
    padded DFT, the periodogram.
