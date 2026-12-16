# ADR 0876: a Thiran design that rounds to an unstable filter is invalid_argument

Status: accepted, 2026-12-15.

## Context

The exact Thiran allpass (ADR 0227) is stable for every `D > N − 1`. In doubles it is not:

- At order 1 and `D` below about `5.6e-17`, `a_1 = (1 − D)/(1 + D)` rounds to 1, a pole on the
  unit circle (found fixing ADR 0875).
- As `D/N` grows, `a` tends to `(1 − z⁻¹)^N`, so the poles crowd at `z = 1`. The coefficients are
  computed to about an ulp, but at order 20 and up even the exact coefficients rounded to doubles
  have a pole outside the circle, from about `D − N + 1 = 85` at order 20 (300 at order 10, 9.5e15
  at order 1).

Every other IIR design already rejects a design whose poles round onto or outside the circle.

## Decision

- After forming `a`, run the step-down of `lpc_to_reflection` (ADR 0210) on it, in doubles. If any
  `|k| ≥ 1`, the call is `invalid_argument` naming `delay`. The step-down is the same code both
  languages already agree on, so the verdict is the same in both.
- Vectors sit far from the limits: each expected design has every `|k|` below 1 by a margin, and
  each rejected one has a first `|k|` of exactly 1 or above 1.001, both from the exact coefficients
  rounded to doubles and stepped down in exact fractions.

## Consequences

- `thiran_allpass(1e-17, 1)`, which returned `[1, 1]`, is now an error, and so are large delays
  for the order. Every design that was stable is unchanged bit for bit.
- Near a limit the verdict can flip back and forth as `D` moves, since it follows rounding.
