# ADR 0825: Odd-to-even ratio on scaled sums

Status: accepted, 2026-12-14. It amends ADR 0141, from the review of ADRs 0141 to 0160.

## Context

`odd_even_ratio` summed the odd and the even heights as given. Near the largest double a sum
passed it: heights `1.5·2^1023` at orders 1 and 3 over `2^1022` at order 2 gave `inf` for 6, and
the same height at orders 1 to 4 gave `nan` for 1. Both languages did this.

## Decision

Each sum runs on its heights over `2^s`, `s` the exponent of that sum's largest height when it
passes 500 and 0 otherwise, exactly; the quotient is multiplied by `2^(s_odd − s_even)` once.
Each sum is scaled on its own, not both by one power: one power for both would send a much
smaller sum below the doubles and give `inf` for a finite ratio. Wherever neither exponent
passes 500, nothing is scaled and the result is the old one to the bit. A ratio past the doubles
is still `inf`.

## Consequences

- Two vectors by hand: the two examples above.
- Tests in both: heights `1.5, 1, 1.5, 1` times `2^1023` or `2^−1000` give 1.5 exactly.
