# ADR 0658: Spectral moments and shape divide far-off edges by a power of 2

Status: accepted, 2026-11-30. Amends ADRs [0121](0121-spectral-moments.md) and
[0126](0126-spectral-shape.md).

## Context

`spectral_moments` integrates `(b − c)³` over each piece of the step density, and
`spectral_shape` also the fourth and fifth powers. A parity probe with the frequencies times
`2^540` found the cubes past the doubles, `∞ − ∞`, so the RMS bandwidth was NaN in both
languages; the fifth powers already pass the doubles near `2^205`. At `2^−540` the cubes underflow
and the bandwidth came out 0. Power, centroid and RMS bandwidth are proportional to the scale of
the frequency axis; skewness and kurtosis do not depend on it.

## Decision

With `e` the exponent of the largest edge `|a_k|`, `|b_k|` of the pieces that overlap the band,
the edges are divided by `2^e` when `|e| > 200` (else `e = 0`), as the cross spectra do (ADR
[0655](0655-cross-spectra-scaled.md)). The densities `d_k` stay as they are, from the unscaled
bins. Power, centroid and RMS bandwidth are multiplied by `2^e` at the end (`+∞` past the
doubles); skewness and kurtosis need nothing. Ordinary axes have `e = 0` and do not change. An
axis past `2^200` with a PSD near the bottom of the doubles can now lose its power to underflow
and raise "no power"; that is far below anything a spectrum measures.

## Consequences

- Five vectors: moments with the frequencies times `2^540` and `2^−540`, shape times `2^540`,
  `2^−540` and `2^210` (only the fifth power passes the doubles there). Their expected values are
  exact fractions; the shape generator divides `m_j` by `2^(j·scale)` so floats hold them. All
  five failed in both languages before.
- Mutation checks: no scaling in shape failed three; not scaling the moments back failed two, and
  so did scaling back all but the centroid; a threshold no edge passes (C#) failed all five.
