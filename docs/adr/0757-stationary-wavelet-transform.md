# ADR 0757: Stationary wavelet transform

Status: accepted, 2026-12-08. Builds on [ADR 0741](0741-dwt-multilevel.md) and
[ADR 0743](0743-dwt-multilevel-scaled-once.md).

## Context

The multilevel discrete wavelet transform halves the length at each level, so its coefficients
change with a shift of the input by one sample. The stationary (undecimated, "à trous") wavelet
transform keeps every coefficient at every level: it is shift invariant, the usual choice for
denoising and for analysis where position matters.

## Decision

- `swt(samples, wavelet, levels)` (C# `Dsp.Swt`, returning `double[][]`) returns
  `[a_L, d_L, …, d_1]`, coarsest first as `dwt_multilevel`, each as long as the samples. With
  `a_0` the samples, level `l` uses the step `s = 2^(l−1)`, the taps spread `s` apart:
  `a_l[k] = Σ_j h_j a_{l−1}[(k + s j) mod N]`, `d_l` likewise with `g`, summed with `j`
  ascending. Level 1 at even `k` is `dwt`.
- `iswt(coefficients, wavelet)` (C# `Dsp.Iswt`) undoes it level by level from the coarsest:
  `a_{l−1}[i] = Σ_j (h_j/2) a_l[(i − s j) mod N] + (g_j/2) d_l[(i − s j) mod N]`. That is the
  transpose with every tap halved; since `HᵀH + GᵀG = 2I` for orthonormal taps at any step, it
  inverts exactly in exact arithmetic. It is the average of the inverses of the two decimated
  transforms (even and odd), the usual definition, but computed in one pass.
- Scaling as `dwt_multilevel` (ADR 0743): the input once by `2^−min(e, 0)`, each level by
  `dwt`'s rule (ADR 0740). The halved taps are exact and their `Σ|h|/2 + Σ|g|/2` is `Σ|h|`,
  so the bound of ADRs 0740 and 0756 holds for the inverse too.
- Rules as the multilevel pair, adjusted to equal lengths: integer `levels ≥ 1`; samples real,
  finite, a nonzero length divisible by `2^levels`; coefficients at least two real, finite
  arrays of the same nonzero length, divisible by `2^(count − 1)`; an approximation past the
  doubles before the last level is `invalid_argument`. The divisibility is not needed for the
  arithmetic, but it keeps every level's coefficients aligned with the decimated transform's,
  as other libraries require.
- The index `s·j` is formed in 64 bits in C#, and C# limits `levels` to below 31.

## Consequences

- 28 vectors in `dwt.json`, the expected values the exact transform in `decimal`, carried from
  level to level and rounded once: Haar by hand and of a constant, db2, db4, db7 (step 8 with
  14 taps on 16 samples) and db10 forward; the inverses of Haar by hand, db3, db10 and of
  subnormals; overflow at the last level both ways and db10 near the largest double; 14 error
  cases. The subnormal forward case uses db2: with Haar a level-2 coefficient ties exactly.
- Tests in both languages: inversion, the weighted energy
  `|a_L|²/2^L + Σ_l |d_l|²/2^l = |x|²`, exact shift invariance, level 1 at even indices against
  `dwt`, step 2 by hand, subnormals rounded once, and the argument rules.
- Mutants 13 of 13 (a fourteenth, `(h a + g d)/2` for the halved taps, is equivalent: halving is
  exact).
- Cost `O(N · 2N_taps · L)`, `N` times more coefficients than the decimated transform.
