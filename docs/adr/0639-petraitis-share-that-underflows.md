# ADR 0639: Petraitis' overlap with a share that underflows

Status: accepted, 2026-11-30. Amends ADR 0599.

## Context

`petraitis_overlap` sums `p_i (ln q_i − ln p_i)` over the kinds with `x_i > 0`. A value of `x`
above 0 can still have a share `p_i = x_i/Σx` that rounds to 0, as 5e−324 does beside two
values of 1. Python then took `math.log(0)`, which raised "math domain error" as a
`ValueError`; C# took `Math.Log(0) = −∞` and `0·∞` made the overlap NaN. A comparison of the
old and new code while moving the overlap indices to in-order sums found it.

## Decision

A share that rounds to 0 adds nothing: `p ln(q/p)` tends to 0 as `p` tends to 0, and the true
term is below the smallest normal double times about 745. The check that `q_i` is above 0
still applies to that kind, since `x` does use it.

## Consequences

- New vector `petraitis_overlap.share_underflows`: `x = (5e−324, 1, 1)`, `y = (1, 1, 1)`,
  expected 2/3 from the generator's exact fractions and 60-digit logarithms. It failed in both
  languages before the change. Mutation check, in each language: taking the logarithm of a
  share of 0 again failed it.
