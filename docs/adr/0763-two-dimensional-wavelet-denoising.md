# ADR 0763: Two-dimensional wavelet denoising

Status: accepted, 2026-12-08. Extends [ADR 0744](0744-wavelet-denoise.md) and
[ADR 0758](0758-stationary-denoise.md) to images; uses
[ADR 0761](0761-multilevel-two-dimensional-dwt.md) and
[ADR 0762](0762-two-dimensional-swt.md).

## Context

Wavelet shrinkage is used most for images, where the 2-D transforms (ADRs 0760 to 0762) now
exist. Donoho and Johnstone's universal threshold carries over unchanged, since the 2-D
transform is orthonormal. In images the noise is usually estimated from the finest diagonal
detail alone, as by Chang, Yu and Vetterli. Edges along the rows or columns leave large values
in the horizontal or vertical details, but few in the diagonal one.

## Decision

- `wavelet_denoise2(samples, wavelet, levels, *, threshold=None, mode="soft",
  stationary=False)` (C# `Dsp.WaveletDenoise2`, the same parameters) returns
  `WaveletDenoise2(samples, threshold, noise)`, the samples 2-D.
  - It is a new function, not a rank-polymorphic `wavelet_denoise`. C# would need a second
    overload anyway, and the 1-D and 2-D results differ in type.
- Decimated: `dwt2_multilevel`, then every horizontal, vertical and diagonal coefficient at
  every level is shrunk, soft or hard as `wavelet_denoise`. The approximation is kept, and
  `idwt2_multilevel` gives the result. With `stationary`, `swt2` and `iswt2` are used instead.
  This equals cycle spinning over all `4^L` shifts of rows and columns.
- The noise is `κ·median(|d|)` over the finest diagonal detail: `RC/4` coefficients decimated,
  all `RC` stationary. The universal threshold is `noise·√(2 ln N)`, `N = R·C`.
- Scaling as ADR 0747. The samples are scaled by the power of 2 that puts their largest
  magnitude in `[2^960, 2^961)`, and the result is scaled back once. Every 2-D coefficient is
  an inner product with a unit-norm basis image, so it is at most `√N` times the top, and the
  same bound covers each intermediate approximation. Neither transform then scales or refuses
  anything.
- Shared steps (the scale, the median and threshold, the shrinkage) are one private helper in
  each language, used by `wavelet_denoise` too. That function's behaviour is unchanged.
- Rules:
  - the samples, `levels` and the wavelet follow `dwt2_multilevel` (or `swt2`);
  - the mode and the threshold follow `wavelet_denoise`.

  Anything else is `invalid_argument`.

## Consequences

- 35 vectors in `wavelet_denoise.json`, against an exact `decimal` 2-D transform (rows then
  columns) with the same κ, median and shrinkage as the 1-D generator:
  - Haar and Daubechies 2, soft and hard;
  - given, zero and huge thresholds;
  - a rectangular image and a constant;
  - noise past the doubles;
  - an approximation past the doubles, and five levels of a constant near the largest double;
  - subnormals;
  - stationary forms of the same, among them a shifted image whose result is shifted the same
    way;
  - 13 error cases.

  Haar with hard shrinkage, or with only the approximation kept stationary, lands on exact ties
  between doubles, so those cases use Daubechies 2. A 1-D array is not a vector case: in C# it
  is a type error, not an argument value.
- Tests in both languages cover:
  - the result equal to the transform shrunk and inverted, and the noise from the diagonal
    alone;
  - zero and huge thresholds;
  - cycle spinning to `10⁻¹⁴`;
  - exact shift invariance, where the decimated result moves;
  - exact scaling by powers of 2;
  - the largest double;
  - the argument rules.

  In Python, five noisy smooth images each come out closer to the clean one than the noisy
  input.
- 66 Python tests fail on the old code. Mutants 16 of 16.
