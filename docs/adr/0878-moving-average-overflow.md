# ADR 0878: a moving-average window whose sum overflows is summed again, scaled down

Status: accepted, 2026-12-15.

## Context

The moving average (ADR 0241) sums each window directly, oldest first, then divides by `N`. With
samples near the largest double the sum can overflow although the mean fits: four copies of the
largest double gave `∞` from the second output on (true: the largest double), and a complex window
gave `∞ + NaN·i`. Found by the fuzz of functions that take a record of extreme finite values
(ADR 0877).

## Decision

- Each window is summed as before. Only when that sum is not finite, the window is summed again,
  in the same order, with every sample times `2^−c`, where `c` is the least integer with
  `2^c ≥ N`; that sum cannot overflow. It is divided by `N`, then multiplied by `2^c`.
- Every window whose sum was finite keeps the old result bit for bit.

## Consequences

- A mean that fits in a double is returned, to rounding, whatever the samples' size. Scaling by a
  power of 2 is exact except where a sample drops into the subnormals, which only loses bits far
  below the rounding of a sum near the largest double.
- A window that overflows costs a second pass; the normal case costs one finiteness check.
