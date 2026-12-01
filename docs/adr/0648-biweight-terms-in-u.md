# ADR 0648: Biweight midcorrelation forms its terms from u, not from the deviation

Status: accepted, 2026-11-30. Amends [ADR 0627](0627-correlations-scaled-first.md) for the
biweight midcorrelation only.

## Context

ADR 0627 divides each record by its largest magnitude before forming deviations. That
protects the Pearson and distance correlations, whose every term depends on that magnitude.
The biweight is different: an outlier far from the median gets weight 0, so the largest
magnitude can belong to a value the measure ignores. Dividing `[1, 2, 2^1023, 4, 5]` by
2^1023 left the other terms near 2^−1021, and their squares underflowed to 0, so Python
raised `ZeroDivisionError` and C# returned NaN. The right answer is finite: the outlier's
weight is 0 and the other four points decide it.

## Decision

The terms are `a = u·w`, not `(x − m)·w`. Since `x − m = 9·MAD·u`, this only drops the
factor `9·MAD` from every term of one record, and that factor cancels in
`Σab/√(Σa² · Σb²)`. Every `u` with a weight is inside (−1, 1), so no square under- or
overflows however far an outlier sits, and no scaling by the largest magnitude is needed.

A record whose largest magnitude is past 2^1022 is first multiplied by 1/4, exactly, so
neither `x − m` nor the mean of the two middle values overflows. `u` is formed as
`(x − m)/MAD/9`; a `u` that overflows to infinity is past 1, so its weight is 0.

## Consequences

- Results can differ from the old ones in the last bits. Every existing vector still passes
  in both languages.
- Two new vectors. `far_outlier` (`[1, 2, 2^1023, 4, 5]` against `[3, 5, 7, 9, 11]`)
  failed in both languages before the change. `near_max` (`x − m` past the largest double,
  with a weight) guards the 1/4 step. Mutation checks: `(x − m)·w` failed 3 cases in
  each language; dropping the 1/4 failed `near_max` in each.
