# ADR 0887: the synchronization estimators scale each value by 2^e, never by a factor 2^e

Status: accepted, 2026-12-15.

## Context

The block synchronization estimators (ADR 0008) bring the largest real or imaginary part of the
input into `[0.5, 1)` by a power of two first, so that `|z|⁴` and `|y|²` neither overflow nor
underflow for any finite input. C# formed that power as a factor, `2^e`, and multiplied each
value by it. For a block whose largest part is subnormal, `e` is above 1023: the factor is
infinite and every product `0 · ∞` or `x · ∞` gave NaN, so `timing_offset`,
`qpsk_frequency_offset`, `qpsk_phase_offset`, `psk8_phase_offset`, `psk16_phase_offset` and
their block forms returned NaN, and `power_frequency_offset` 0. Python scales each value with
`ldexp` and was right. A cross-language differential fuzz (every vector case with its data scaled
by 2^-1060, Python's result checked by the C# runner) found it.

## Decision

- C# keeps the exponent `e` and scales each part with `ScaleB(x, e)`, as Python does. The
  scaling is exact, so every input that is not subnormal gives the same result bit for bit.

## Consequences

- A subnormal block gives the same estimate as the same values times any power of two.
- New vectors with whole-number values times 2^-1070 (exact as subnormals), one for each
  estimator, with expected values derived by hand.
