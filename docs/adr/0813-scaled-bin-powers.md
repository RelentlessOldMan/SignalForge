# ADR 0813: Bin powers that do not underflow

Status: accepted, 2026-12-11. It amends the bins-as-rectangles convention, from the review of
ADRs 0119 to 0140.

## Context

The spectral measurements take each bin's power as `PSD_k·Δ`. On a small PSD with small bins
(`1e-303` at `1e-20` Hz spacing) every product is subnormal or 0 though the PSD is normal, so
results that do not depend on the scale were wrong: occupied bandwidth spanned the whole band,
the centroid was off by 3 % and the skewness by 70 %.

## Decision

- `_scaled_bins`/`ScaledBins` returns the powers times `2^−s` with `s ≤ 0`: the spacing times
  `2^−s`, exactly, as far as leaves the largest power below `2^960` (so the sum of up to `2^63`
  of them stays finite) and the spacing below `2^1000`. `s` is 0 when the largest power is
  already past `2^959`, so nothing that worked before can overflow now.
- Multiplying by `2^−s` and back is exact wherever `PSD_k·Δ` was normal, so every power, and
  every result formed from them, is the old one to the bit there.
- A caller that forms densities divides by the widths times `2^−s`, also exactly, so a density
  is the old one to the bit where the old power was normal and right where it was not.
- `_bins`/`Bins` keep their meaning: they scale the powers back. Callers move one group at a
  time; occupied bandwidth, `spectral_moments` and `spectral_shape` move first. A power that is
  an output (total power, the moments' power) is scaled back and may still be subnormal, as
  the true value is.
- The "psd too large" check is unchanged in meaning: the scaled total is past the doubles
  exactly when the true one is.

## Consequences

- Three vectors by hand in exact fractions: two bins `2^−60` Hz wide on a PSD near `2^−1000`.
- Tests in both: powers of 2 on the axis and the PSD scale the edges, centroid and RMS bandwidth
  exactly and leave the shape unchanged.
- The other callers of `_bins`/`Bins` remain to move; they are listed in `docs/status.md`.
