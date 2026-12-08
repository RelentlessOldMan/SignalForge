# ADR 0750: Weighted cross-validation drops the gaps at either end

Status: accepted, 2026-12-08. Amends [ADR 0746](0746-whittaker-eilers-weighted-cv.md).

## Context

The review of ADR 0746 found that a run of gaps (weights of 0) at either end of the samples
ruins the weighted cross-validation score. With weights 1 on samples 4 to 10 of 20, order 6 and
`λ = 10¹⁰`, the score was 0.0213 against the exact 0.00272, and the same shape at other places
was off by up to a factor of 8. Gaps in the middle were fine.

The rows of the weighted QR's `R` over an end gap come from the difference rows alone. Takahashi's
recurrence for `(RᵀR)⁻¹` runs through them, and they lost the digits. Reversing the samples for
the first half (ADR 0746) helps only one end, and only when the gaps are not on that end.

## Decision

Before the two QR passes, the weighted path drops every sample before the first weight above 0
and after the last, computes the leave-one-out errors of what is left, and gives 0 for the
dropped samples, as it does for any gap. The score is then the trimmed samples' score exactly,
not approximately:

- In the full problem, the trend over an end gap is free. Continuing the polynomial of degree
  `d − 1` through the `d` trend values next to the gap makes every difference row that reaches
  into the gap 0. The rows left are exactly the trimmed problem's, so the trimmed problem's
  minimum is the full problem's, with the same trend on the samples kept.
- The same holds for each refit that leaves one sample out, since it leaves the end gaps alone.
- Gaps add nothing to either sum of the score.

The samples at the dropped gaps still set the power of 2 the samples are scaled by, which leaves
the result unchanged to the bit. At least `order + 1` weights are above 0, and they all lie
between the ends, so what is left is always longer than the order.

## Consequences

- The four shapes in the test (gaps at both ends, at the start, at the end, and around the
  middle) agree with exact leave-one-out refits to `10⁻¹⁰`. Three new vectors from the generator's
  exact rationals cover the same shapes in both languages.
- In C#, the test checks the identity itself: a gapped series with `10⁶` in the gaps gives the
  trimmed series' score to `10⁻¹⁰`.
- Mutants 5 of 5: dropping either trim, or putting the trimmed errors in the wrong place.
- A gap in the middle is unchanged: the trend there is not free, and the review found no loss.
