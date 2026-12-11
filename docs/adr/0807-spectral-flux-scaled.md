# ADR 0807: Spectral flux from scaled widths, densities and rises

Status: accepted, 2026-12-11. It amends [ADR 0129](0129-spectral-flux.md), from the review of
ADRs 0119 to 0140.

## Context

`flux = sqrt(Σ Δ_k² w_k)` was formed from the rises and widths as given, and with `normalize`
each frame's densities were divided by their band power as given:

- A rise of `2^1000` squared is past the doubles (flux inf); a rise of `2^−1000` squared
  underflows (flux 0).
- Normalized, the unit-power densities scale as one over the band width: on bins `2^600` Hz wide
  their rises squared underflowed (flux 0), on bins `2^−600` Hz wide they overflowed (inf).
- A band power past the doubles made every normalized density 0, and on subnormal widths each
  product lost bits.

## Decision

- **The widths over `2^v`**, `v` the exponent of the widest rounded down to even, so `v/2` is
  whole and the square root can be scaled back exactly.
- **With `normalize`, each frame's densities over `2^e`** of its largest, before its band
  power; the unit-power densities are then the true ones times `2^v`.
- **The rises over `2^r`** of the largest magnitude, before squaring.
- **The flux scaled back** by `2^(r + v/2)`, or `2^(r − v/2)` normalized. Every step is a power-of-2
  scaling, so wherever nothing over- or underflowed before, the flux is the old one to the bit.

## Consequences

- Seven vectors, worked by hand in exact fractions: raw rises and falls times `2^±1000`,
  normalized frames on bins `2^±600` Hz wide, and both on 2 Hz bins, whose width exponent is
  odd. The generator takes the square root of a Fraction past the doubles by splitting out a
  power of 4.
- Tests in both that scaling the axis by `2^k` (k even) and the frames by `2^j` scales the flux
  by `2^(j + k/2)`, or `2^(−k/2)` normalized, to the bit, including subnormal widths.
- Bin powers that underflow before the densities are formed remain an open lead shared with the
  other step-density measures.
