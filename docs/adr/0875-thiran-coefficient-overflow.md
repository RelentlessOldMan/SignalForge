# ADR 0875: a Thiran coefficient past the doubles is invalid_argument

Status: accepted, 2026-12-15.

## Context

`thiran_allpass` (ADR 0227) forms each `a_k` as a product of ratios in a fixed order, so both
languages agree bit for bit. At order 1 and a subnormal `D`, the first ratio `(D − 1)/D` overflows,
and `a_1` came back infinite, although the true `a_1 = −(D − 1)/(D + 1)` is about 1.

## Decision

- A coefficient that comes out NaN or infinite is `invalid_argument` naming `delay`. The order of
  evaluation is not changed, since that would move every other design by ulps.
- Not decided here: for `D` up to about `1e-17` at order 1, `a_1` rounds to exactly 1, a pole on the
  unit circle. That is a stability question for its own ADR (status: Next).

## Consequences

- Every call that returned finite coefficients is unchanged bit for bit.
