# ADR 0744: Wavelet denoising by the universal threshold

Status: accepted, 2026-12-07; computed on scaled samples by ADR 0745.

## Context

With the multilevel transform (ADR 0741) the usual next step is shrinkage: transform, shrink the
detail coefficients toward 0, transform back. Donoho and Johnstone's universal threshold
(Biometrika 81, 1994) is the common default: the noise level `σ` from the median absolute finest
detail, and the threshold `σ·√(2 ln N)`. Implementations differ in the median (about 0 or about
the median), the scale constant, which levels are shrunk, soft or hard shrinkage, and whether
the approximation is touched, so both languages need one rule.

## Decision

- **API.** `wavelet_denoise(samples, wavelet, levels, *, threshold=None, mode="soft")` returns
  `WaveletDenoise(samples, threshold, noise)`. C#: `Dsp.WaveletDenoise(samples, wavelet, levels,
  threshold = null, mode = ThresholdMode.Soft)` returning the record `WaveletDenoise`, with the
  enum `ThresholdMode` (`Soft`, `Hard`); Python names them `"soft"` and `"hard"`.
- **Noise.** `noise = κ·m`, `κ = 1/Φ⁻¹(3/4) = 1.4826022185056018` (the Hampel filter's, ADRs
  0235 and 0742), `m` the median of `|d_1|`, the finest detail's magnitudes, about 0: the middle
  one, or the mean of the two middle ones for an even count (`(lo + hi)/2` on the scaled
  coefficients since ADR 0745). Always reported, also when the threshold is given.
- **Threshold.** Given: finite and at least 0. Otherwise `noise·√(2·ln N)`, `N` the number of
  samples, in that order of operations in both languages.
- **Shrinkage.** Every detail coefficient, at every level; the approximation `a_L` is kept.
  Soft: `0` where `|c| ≤ λ`, else `c − λ·sign(c)` (as `dead_zone`, ADR 0246). Hard: `0` where
  `|c| ≤ λ`, else `c`. The samples are `idwt_multilevel` of the shrunk coefficients.
- **Rules.** Those of `dwt_multilevel` (ADR 0741), and an unknown mode is an invalid argument.
  Since ADR 0745 an intermediate level past the doubles is not refused.

## Consequences

- **Limitation:** one threshold for every level, from the finest detail's noise. Level-dependent
  thresholds (SureShrink, BayesShrink) and translation-invariant (cycle-spinning) denoising are
  not built. The noise estimate assumes white Gaussian noise that dominates the finest detail.
- `noise` and the threshold are reported `inf` where past the doubles; since ADR 0745 the
  shrinkage uses their finite scaled values, and the threshold can be `inf` with the noise
  finite.
- Expected values: a stdlib generator computes the transform, the median, `κ` (from the normal
  distribution in `decimal`, by bisection on a series for `erf`), `√(2 ln N)`, the shrinkage and
  the inverse in `decimal` at 40 digits, independent of the code; each case checks that no
  coefficient is within `10⁻⁹·λ` of the threshold, so rounding cannot flip a decision.
- Mutants: Python 8 of 8, C# 9 of 9 (the even median, its halving, `N` in the threshold, soft
  against hard, the mode check, the threshold checks, the approximation kept, `|c| ≤ λ` against
  `<`). The boundary mutant survived until a hard-shrinkage test at `|c| = λ` was added; for soft
  it is equivalent, since `c − λ·sign(c)` is 0 there.
