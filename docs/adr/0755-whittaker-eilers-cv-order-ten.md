# ADR 0755: Cross-validation takes orders up to 10

Status: accepted, 2026-12-08. Amends the order rule of
[ADR 0726](0726-whittaker-eilers-cross-validation.md) and
[ADR 0746](0746-whittaker-eilers-weighted-cv.md).

## Context

ADR 0739 lifted the trend's order limit from 6 to 10. The score kept 6, because `1 − h` already
lost digits at order 6 (up to `10⁻⁶`). Since ADRs 0753 and 0754 the score solves each refit
directly, weighted or not.

Against exact rational refits (n = 16 and 30, `λ` from `10⁻³` to `10¹²`, with and without
uneven weights), orders 7 and 8 are within `7·10⁻¹³` and order 10 within `1.3·10⁻¹¹`.

## Decision

The score takes integer orders from 1 to 10, as the trend does. Order 11 and above is
`invalid_argument`.

## Consequences

- 12 vectors at orders 7, 8 and 10 from exact refits, unweighted and weighted, at relative
  tolerance `10⁻¹⁰`. The order-too-high vector moves to 11.
- A Python test at orders 7 to 10 against exact refits, weighted and not.
- The cost is `O(n d³)`, about 4.6 times order 6's at order 10.
- Mutants 4 of 4: the limit at 9 or 11, in each language.
