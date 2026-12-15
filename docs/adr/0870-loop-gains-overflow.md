# ADR 0870: loop gains past the doubles are rejected

Status: accepted, 2026-12-15.

## Context

`pi_loop_gains` checks that its three arguments are finite and in range, but finite arguments can
still give gains that are not: a huge damping makes `4ζθ` infinity times an underflowed `θ = 0`,
which is NaN, and a subnormal detector gain divides a gain of order 1 past the doubles.

## Decision

- If `kp` or `ki` is NaN or infinite, the call is `invalid_argument` ("the gains are past the
  doubles"). It names no parameter, because which argument is to blame depends on the others.
- A gain that underflows to 0 is still returned: it is the double nearest the true value.

## Consequences

- Every call that returned finite gains is unchanged bit for bit.
