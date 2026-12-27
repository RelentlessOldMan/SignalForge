# ADR 0991: Image rejection without cancellation

Status: accepted, 2026-12-26.

## Context

`iq_image_rejection_db` computed `10·log10((1 + g² + 2g·cos φ)/(1 + g² − 2g·cos φ))` as
written. Near no imbalance the denominator is a difference of numbers near 2, so a gain of 0 dB
with a phase of 1e-9 gave `inf` where the value is about 186.02 dB; past `g ≈ 1e154` the squares
overflowed and the result was NaN; at the float π Python raised "math domain error" from
`log10` of a negative rounding of the numerator. A deep review of the channel module found it in
both languages.

## Decision

With `h = 10^(−|gain_db|/20) = min(g, 1/g)` (the ratio is the same for `g` and `1/g`), the
numerator and denominator are `(1 − h)² + 4h·cos²(φ/2)` and `(1 − h)² + 4h·sin²(φ/2)`, sums of
squares with no cancellation. Each is taken as a norm scaled by its larger part, so neither
square underflows or overflows, and the result is `20·(log10 num − log10 den)`. Near 0 dB that
difference itself cancels, so when `x = 4h·cos φ/den²` (exactly `num²/den² − 1`) is below 0.5 in
size, the result is `10·log1p(x)/ln 10`. `den = 0` (no imbalance) stays `+inf`. `num` is never
0: `1 − h = 0` only at `h = 1`, and `cos(φ/2)` has no zero at a double.

## Consequences

- Both languages change the same way. Seven vectors with analytical values pin a tiny phase, a
  phase whose `sin²` is past the doubles, the float π, gains past the squares on both sides, a
  gain whose `g` is subnormal, and one near the largest double. Mutants 6 of 6.
- A phase of 5e-324 at 0 dB still gives `+inf`: `φ/2` rounds to 0, where the value is about
  6472 dB. Recorded under Not built.
