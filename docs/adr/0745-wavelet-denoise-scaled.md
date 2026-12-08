# ADR 0745: Wavelet denoising computes on the samples scaled into [1, 2)

Status: accepted, 2026-12-07. Amended by [ADR 0747](0747-wavelet-denoise-top-960.md): the top
is scaled into `[2^960, 2^961)`, not `[1, 2)`, which pushed small samples beside a huge top into
the subnormals.

## Context

ADR 0744 took the median, the noise and the threshold from `dwt_multilevel`'s coefficients,
which are scaled back to the samples' size. The review of ADR 0744 found two faults at the ends
of the doubles, each probed in both languages:

- **Subnormal details.** Each finest detail was rounded to the subnormals before the median
  read it, the even median then halved each middle value (rounding again), and the noise
  rounded before the threshold. Haar of `(3, 0, 7, 0, 13, 0, 1, 0)·2⁻¹⁰⁷⁴` gave `λ = 8` ulps
  where the exact `λ` is `10.7`, and kept a detail of `9.19` ulps, 14% below the exact
  threshold. The same samples times `2⁷⁴` gave the exact decisions.
- **Details past the doubles.** Haar of `[BIG, −BIG]` gives `d_1 = √2·BIG = inf`. With a given
  threshold the infinity survived shrinkage and `idwt_multilevel` refused it, with a message
  naming `coefficients`, an argument the caller never passed. The exact result with
  `threshold = BIG` is `±(1 − 1/√2)·BIG`. Also, an approximation past the doubles before the
  last level was refused (`dwt_multilevel`'s rule), though the denoised samples fit.

## Decision

- The denoiser scales the samples by `2^−s`, `s` the exponent of their largest magnitude, so it
  lies in `[1, 2)`; this is exact both ways where nothing is subnormal. The transform, the
  median, the noise, the threshold (a given one scaled by `2^−s` too), the shrinkage and the
  inverse are all computed there, and the samples, the noise and a computed threshold are
  scaled back by `2^s`, each rounded once; a given threshold is reported as given.
- The even median is `(lo + hi)/2`, rounded once: in the scaled domain `lo + hi` cannot
  overflow. It replaces `lo/2 + hi/2`, which rounded each half in the subnormals.
- A threshold of `−0` is reported as `0`.
- So `wavelet_denoise(2^k·x)` is `2^k·wavelet_denoise(x)`, rounded once, for every `k` where
  `2^k·x` is exact, and no intermediate level is refused for leaving the doubles: the rules
  are `dwt_multilevel`'s except that one.

## Consequences

- The noise and a computed threshold are reported `inf` where past the doubles, but the
  denoising used their finite scaled values. The threshold can be `inf` while the noise is
  finite (noise above `BIG/√(2 ln N)`).
- **Limitation:** details more than `2¹⁰²²` below the largest sample are subnormal even when
  scaled, so they are rounded before the median. A given threshold more than that far below the
  largest sample may round to the subnormals when scaled. (Replaced by ADR 0747: "as any
  transform of such samples rounds them" was false, since `dwt_multilevel` scales only up.)
- Expected values: the generator's decimal arithmetic needs no change for scaling; it now runs
  at 60 digits and settles Haar's exact ties between two doubles half to even (the averages of
  doubles in `huge_threshold`, found by the review, were 1 ulp off). New vectors: `subnormal`,
  `detail_past_the_doubles`, `approximation_past_the_doubles`, `negative_zero_threshold`, and
  error cases for `-inf`, `"Soft"`, empty samples and negative levels.
- Mutants: Python 6 of 6, C# 6 of 6 (no scaling, scaling only down, the given threshold
  unscaled, the noise unscaled, `−0`, the halved median). The halved median survived until a
  test with one-ulp details beside a top of 1 was added.
