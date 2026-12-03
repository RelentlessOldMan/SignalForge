# ADR 0703: Spectral flatness with the exponents split from the logs

Status: accepted, 2026-12-02. Amends [ADR 0120](0120-spectral-flatness.md).

## Context

ADR 0686's every-op probe flagged `spectral_flatness` of a flat PSD far from 1. The geometric
mean was `exp(Σ w_k ln d_k / W)`: at a level near `2^900` the logs are near 625, so their
rounding, about `625 ε`, came back through `exp` as a relative error of up to `4e-14` in `G`.
A flat PSD then gave flatness above 1 in about half of random levels (`1.0000000000000417` at
`1.7·2^900`), though the AM–GM inequality puts it at most 1, and the error did not shrink for
ordinary spreads. Separately, `G/A` was computed from `G`: where `G` is subnormal it has lost
bits that the ratio still needs (`[2^−1074, 3·2^−1000]` gave flatness off by `2e-12`).

## Decision

Both languages write each density as `d_k = m_k 2^(e_k)` with `m_k` in `[1/2, 1)` (Python
`frexp`) or `[1, 2)` (C# `ILogB`), and `A = m_A 2^(e_A)` likewise. With
`t = Σ w_k (ln m_k + (e_k − e_A) ln 2) / W` (the exponent differences are whole, so their part
is exact up to one rounding of `ln 2`):

- `ln(G/A) = min(t − ln m_A, 0)`; flatness is its `exp` and the dB value `10 ln(G/A)/ln 10`, so
  neither is computed from a rounded or subnormal `G`, and flatness is never above 1;
- `G = min(exp(t − j ln 2) 2^(e_A + j), A)` with `j` the nearest whole number to `t/ln 2`, so `G`
  is right where `t` is past `exp`'s range (`[2^−1074, 2^1023]`, `t ≈ −726`) and never above
  `A`.

The rounding left in `t` grows with the spread of the exponents, not with `|ln d|`: against
50-digit references on 2000 random PSDs at levels up to `2^±900`, the worst relative error went
from `2.4e-13` to `9e-15` in both `G` and the flatness.

## Consequences

- Tests in both languages: a flat PSD at `1.7·2^k`, `k = ±500, ±900`, gives flatness in
  `[1 − 4.5e-16, 1]` and `G` within `4.5e-16` of the level; at `0x1.f35196bbc152ap+23` (6 bins),
  where `t` rounds above `ln m_A`, flatness is exactly 1 and `G ≤ A`; the two subnormal and
  past-`exp` inputs above. All but the last failed on the old code in each language.
- Mutants: dropping either clamp, taking the logs of the unsplit densities, `j = 0`, or flatness
  as `G/A` fails the tests in both languages.
- Vectors: `flat_far_level`, `subnormal_geometric_mean` and `geometric_mean_past_exp`, worked
  by hand; the first two fail on the old code.
- A PSD of densities spread over the whole double range still leaves `t` with a rounding near
  `1e-13`, which reaches `G`; that is the input's conditioning, not this method's.
