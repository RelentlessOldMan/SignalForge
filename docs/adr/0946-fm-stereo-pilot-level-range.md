# ADR 0946: the FM stereo pilot level near the ends of the doubles

Status: accepted, 2026-12-17.

## Context

ADR 0939's `fm_stereo_pilot_level` steps `y ← y + s·(z − y)` and raises when `y` is not finite.
`z − y` overflows when `z` and `y` have opposite signs near the ends of the doubles
(`[0.8e308, −0.8e308]` at phase `π/2`, smoothing 1), although the new level, a weighted mean of
`y` and `z` for `s` in `(0, 1]`, always lies between them.

## Decision

- When `z − y` is infinite, the step is `h = s·(z/2 − y/2)` and `y ← (y + h) + h`. Halving is exact here, `y + h` lies between `y` and `(y + z)/2`, and the
  sum is within a rounding or two of the exact mean. Elsewhere the step is the old one, bit for bit.
- A `z = (2x)·sin φ` past the doubles still raises, as ADR 0939 decided (there `h` is infinite
  too, or `z` is NaN); with `z` finite the level cannot leave the doubles.
- The `level_overflow` error vector becomes three by-hand value cases at smoothing 1, 1/2 and
  1/4, and a fourth in powers of two whose level comes back to 0 exactly.

## Consequences

- No result changes where the old code returned one.
