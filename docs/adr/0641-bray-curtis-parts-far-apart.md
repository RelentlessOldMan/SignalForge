# ADR 0641: The Bray–Curtis parts with values far apart in size

Status: accepted, 2026-11-30. Amends ADR 0582 and ADR 0583.

## Context

`bray_curtis_balanced` and `bray_curtis_gradient` divided both records by the larger of
their largest values before summing `A`, `B` and `C`. When the shared part `A` and the
smaller unshared part were both far below that top, both rounded to 0: `x = [5e299]`,
`y = [1e−300]` gave 0/0, `ZeroDivisionError` in Python and NaN in C#, where the balanced
part is 0 and the gradient part is 1 to double precision. The division kept the products in
the gradient part's `|B − C|·A/((2A + B + C)(A + min(B, C)))` inside the double range, so it
could not simply be dropped.

A comparison of the old and new code while moving the beta indices to in-order sums led to
it, by way of the same fault in Horn's overlap (ADR 0640).

## Decision

- The records are scaled by `2^−k` only, with `k` as for Horn's overlap: the least that keeps
  the totals finite. Most records are not scaled at all.
- The gradient part is formed as two ratios, `(|B − C|/(2A + B + C))·(A/(A + min(B, C)))`,
  each from 0 to 1, so no product overflows or underflows.
- Ružička's replacement and richness-difference parts and Ružička's similarity keep the
  division: their denominators hold the larger record's total, so a part that rounds to 0
  there changes the result by less than the smallest double.

## Consequences

- Results can differ from before in the last bits.
- Limitation: when `k > 0`, values below `2^(k − 1074)` lose bits or round to 0. If a whole
  record rounds to 0 that way, both parts are `invalid_argument` ("too far apart in size"),
  though the exact value exists.
- New vectors: `.records_apart`, `.totals_overflow_tiny_shared` and the error case
  `.too_far_apart` for both parts, all 6 failing in both languages before the change, and
  `bray_curtis_gradient.products_past_double` and `.products_below_double`, which pass on the
  old form and fail on an unfactored new one. Mutation checks, in each language: no scaling
  failed 7 cases in Python and 5 in C#, no check for a total of 0 2, and the unfactored
  gradient product 5 in Python and 4 in C#.
