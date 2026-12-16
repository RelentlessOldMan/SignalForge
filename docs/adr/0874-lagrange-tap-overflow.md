# ADR 0874: Lagrange taps past the doubles are invalid_argument

Status: accepted, 2026-12-15.

## Context

`lagrange_fir` (ADR 0225) takes any finite delay `D`. Its taps grow like `|D|^N/N!`, so a delay far
from 0 (`1e100` at order 4, `1e308` at any order) gave infinite taps in both languages.

## Decision

- A tap that comes out infinite is `invalid_argument` naming `delay`. The taps are products
  computed in increasing `m`; when `D` is far from 0 every factor exceeds 1 in magnitude, so an
  infinite product means the true tap is past the doubles too.
- Huge finite taps are returned: they are the doubles nearest the true values, however useless as
  an interpolator.

## Consequences

- Every call that returned finite taps is unchanged bit for bit.
