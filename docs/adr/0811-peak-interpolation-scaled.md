# ADR 0811: Peak interpolation near the largest double

Status: accepted, 2026-12-11. It amends [ADR 0136](0136-peak-interpolation.md), from the review of
ADRs 0119 to 0140.

## Context

The parabola through `α, β, γ` was fitted on the values as given:

- On the linear scale `α − 2β + γ` is infinite once `2β` passes the largest double, near `β ≈
  9e307`. The offset became −0 and the height the clamped `β`, though the true fit is ordinary
  (offset −1/6, height `β(1 + 1/96)` for `3/4, 1, 1/2` times `2^1023`).
- On the dB scale the height `10^(v/10)` of the vertex `v` rounds past the doubles when the peak
  is the largest double, even with equal neighbours, where the height is the peak itself. Python
  raised `OverflowError`; C# gave inf.

## Decision

- **Linear:** divide the three by `2^e`, the power of 2 just above `β`, exactly; fit; scale the
  height `β' + r'` back by `2^e`. Every step is exact scaling, so the fit is the old one to the
  bit wherever nothing overflowed. A height past the doubles is inf.
- **dB:** the height is `β · 10^(r/10)` with `r = −(α − γ)·offset/4` the vertex's rise in dB over
  the peak bin, so equal neighbours give the peak to the bit. This rounds differently from
  `10^(v/10)`, so it agrees with the old height to rounding, not to the bit; for large values it
  is closer, since `v` itself carries the rounding of a large dB value.

## Consequences

- Three vectors by hand on `2^−10` Hz bins: linear `3·2^1021, 2^1023, 2^1022`; dB at the largest
  double with equal neighbours; dB `2^1021, 2^1023, 2^1022`, height `2^(1023 + 1/24)`.
- Tests in both: powers of 2 on the three scale the linear height to the bit and the dB height to
  rounding; equal neighbours at the largest double give the largest double.
