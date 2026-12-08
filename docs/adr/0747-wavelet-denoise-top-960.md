# ADR 0747: Wavelet denoising scales its top to 2^960, not into [1, 2)

Status: accepted, 2026-12-07. Amends [ADR 0745](0745-wavelet-denoise-scaled.md). Corrected by
[ADR 0749](0749-wavelet-denoise-scale-pinned.md): ADR 0745's code got the decisions below right
and only the values wrong; a top at `2^1020` does not overflow six levels, so the mutant counts
were overstated; the bound below is `2^994`, not `2^993`.

## Context

ADR 0745 scaled the samples so their largest magnitude lay in `[1, 2)`. The review of ADR 0745
found that this scales a top near `2^1000` down by `2^1000`, and a sample `2^−60` beside it into
the subnormals, where ADR 0744's unscaled code kept it normal. Probed in both languages, haar,
one level, samples `[2^1000, 2^1000, 0, 1.3·2^−60]`:

- with threshold 0 the last sample came back `4·10⁻⁵` off, not to the last bit;
- in hard mode with a threshold 3% below the pair's detail `y/√2`, the detail was removed, and
  3% above it was kept with the same `4·10⁻⁵` error.

ADR 0745's limitation, "as any transform of such samples rounds them", was false:
`dwt_multilevel` scales only up (ADR 0740), and gets these samples right.

## Decision

- The denoiser scales the samples by `2^−s` so their largest magnitude lies in
  `[2^960, 2^961)`, `s = e − 960` for the top's exponent `e`. Everything else in ADR 0745 stays:
  all of the work is done there and the samples, the noise and a computed threshold are scaled
  back once; a given threshold is reported as given.
- **Why 960.** Every coefficient of an orthonormal periodic transform is at most `‖x‖₂ ≤ √N·top`,
  and a partial sum at most `Σ|h| < 1.7` times a level's largest input. With `N < 2^63`
  (`levels < 63`) that is below `2^960 · 2^32 · 2`. The median, the noise
  (`1.4826·median`) and the universal threshold (`√(2 ln N) < 10` times the noise) stay below
  `2^1000`. A constant at six haar levels, `a_6 = 8·top`, overflows with a top at `2^1020`,
  which the tests check.
- Below, a sample down to `2^1982` below the top is still normal when scaled, against `2^1022`
  under ADR 0745: no sample at or above `2^−1074` that is exact in doubles is pushed into the
  subnormals unless it is more than `2^1982` below the top.
- `wavelet_denoise(2^k·x)` is still `2^k·wavelet_denoise(x)`, rounded once, for every `k`
  where `2^k·x` is exact: both scale to the same samples.

## Consequences

- ADR 0745's limitation is replaced: a detail more than `2^1982` below the largest sample is
  subnormal when scaled and rounded before the median. A given threshold more than `2^1982`
  below the top rounds when scaled, and is still reported as given.
- A denoised sample past the largest double is `inf`, as any output past the doubles is in
  SignalForge, and Python warns (NumPy's overflow warning). Documented in the docstrings now.
- Commit 32ae7ec9's message said ADR 0745 gave `2^k` times the result "to the bit"; that holds
  only where the result is not subnormal, as ADR 0745 itself says ("rounded once").
- The generator's snap of near-ties to the tie (ADR 0745) never changed a value: the 60 digits
  were the fix. It is now a check that no value is within `10⁻⁴⁵` of a tie between two doubles
  without being at it.
- New vectors: `small_beside_huge`, `small_detail_kept`, `small_detail_removed`,
  `negative_near_the_largest`, `six_levels_near_the_largest`, `tiny_threshold_beside_huge`.
- Mutants: Python 6 of 6, C# 4 of 4 (the scale from the largest value or from the first sample,
  the given threshold reported after scaling, no offset, an offset of the wrong sign, a top at
  `2^1020`). The last survived until the six-level test was added; the three before it were
  ADR 0745's survivors.
