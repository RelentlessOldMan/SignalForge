# ADR 0806: Spectral slope from a scaled axis and PSD

Status: accepted, 2026-12-11. It amends [ADR 0127](0127-spectral-slope.md), from the review of
ADRs 0119 to 0140.

## Context

`spectral_slope` formed `level = Σ y (b − a)/W` and `slope = Σ y ((b − c)² − (a − c)²)/2 /
(W³/12)` from the frequencies and densities as given:

- On `f = [0, 10¹¹⁰]` the width cubed is past the doubles: Python's `W**3` raised
  `OverflowError`, and C# gave a slope of 0.
- On `f = [0, 10⁻¹¹⁰]` it underflows to 0: Python raised `ZeroDivisionError`, C# gave +∞.
- The band was rejected as having no power when `Σ d (b − a)` rounded to 0, though a density in
  it was positive: density `2⁻¹⁰⁰⁰` over a band `2⁻⁸⁰` Hz wide.

## Decision

- **The axis over `2^k`**, `k` the exponent of the farther band edge, and **`y` over `2^e`**,
  `e` the exponent of its largest magnitude (linear or dB), both exactly, before the sums.
  The level is homogeneous of degree 1 in `y` and 0 in the axis, the slope of degree 1 in `y`
  and −1 in the axis, and the center of degree 1 in the axis. So they are scaled back by `2^e`,
  `2^(e−k)` and `2^k`: wherever nothing over- or underflowed before, each is the old value to
  the bit, and now only a fit whose answer is past the doubles is infinite.
- **Scaling `y` too**, because the axis scaling alone multiplies every width by `2^−k`; on a
  narrow axis with a PSD near the largest double, the scaled sum `Σ y (b − a)` would overflow
  where the band power did not (`flat_near_largest`).
- **The band needs a positive density**, not a positive rounded power: some overlapping bin
  with `d > 0`.

## Consequences

- Three vectors, worked by hand in exact fractions: `line_wide` and `line_narrow` (the four-bin
  line on bins `2^±400` Hz wide) and `flat_near_largest`.
- Tests in both that scaling the axis by `2^k` and the PSD by `2^j` scales the center, level and
  slope by `2^k`, `2^j` and `2^(j−k)` exactly, and that a band inside one tiny bin is fitted.
- An axis whose band width is itself past the doubles, and bin powers that underflow before the
  densities are formed, remain open leads shared with the other step-density measures.
