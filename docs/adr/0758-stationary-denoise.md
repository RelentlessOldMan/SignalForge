# ADR 0758: Translation-invariant wavelet denoising

Status: accepted, 2026-12-08. Amends [ADR 0744](0744-wavelet-denoise.md); uses
[ADR 0757](0757-stationary-wavelet-transform.md).

## Context

Shrinking the decimated transform makes artifacts near edges that depend on where the edge falls
against the decimation grid: shift the input by one sample and the result changes shape. Coifman
and Donoho's cycle spinning averages the denoised result over every shift. With the stationary
wavelet transform and its inverse (the average of the decimated inverses) that average is
computed in one pass.

## Decision

- `wavelet_denoise` takes a keyword `stationary` (default false; C# `bool stationary = false`,
  after `mode`). With it the details of `swt` are shrunk, the approximation kept, and `iswt`
  gives the samples. A keyword rather than a new function: everything else (noise estimate,
  threshold, modes, scaling, rules, result) is the same.
- The noise is `κ·median(|d_1|)` over all `N` coefficients of the finest stationary detail.
  They are correlated, but each still has variance `σ²` for white noise, since `g` has unit
  norm. The universal threshold is still `noise·√(2 ln N)`, `N` the number of samples. The
  decimated code now writes it as `ln N` rather than `ln(2·|d_1|)`, the same number.
- ADR 0747's scaling holds: each `swt` coefficient at level `l` and index `k` is the decimated
  level-`l` coefficient of the input rotated by `k`, at most `√N` times the largest sample, and
  `iswt`'s intermediate approximations are averages of `idwt_multilevel`'s.
- Python accepts any truthy `stationary`, as its other flags do (`comb_filter`'s `feedback`).

## Consequences

- 11 vectors in `wavelet_denoise.json` against an exact `decimal` stationary transform: Haar and
  Daubechies 2, soft and hard, universal and given thresholds, a rotated input whose result is
  the rotated result, 0 and huge thresholds, a constant near the largest double at six levels,
  subnormals; and 2 error cases. Haar with hard shrinkage or subnormals lands on exact ties
  between doubles, which the generator refuses, so those cases use Daubechies 2.
- Tests in both languages: the result equals the average over all `2^L` rotations of the
  decimated denoiser at a given threshold (to `10⁻¹⁴`); exact shift invariance, where the
  decimated result moves; the noise and threshold from every finest detail. In Python, ten
  noisy signals that each come out closer to the clean one than with the decimated denoiser.
- Mutants 6 of 6.
