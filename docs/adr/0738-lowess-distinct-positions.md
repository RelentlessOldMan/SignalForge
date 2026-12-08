# ADR 0738: LOWESS at positions counts distinct positions for the interpolating fit

Status: accepted, 2026-12-07. Amends [ADR 0735](0735-lowess-interpolating-fit.md).

## Context

ADR 0735 takes the fit at the sample's own position where the fit interpolates: where
`m − 1 ≤ degree`, `m` the distinct weighing `v = d_j/s`, the fit is the degree 0 fit of the
rows with `v = 0`. The review of ADRs 0733–0735 found that `v` can underflow to 0 where the
position differs. `lowess([1, -1, 0.5, 0.25], 4, iterations=0, degree=2,
positions=[0, 5e-324, 4, 8])` gave `[0, 0, 0.5, 0.25]`: at 0 the weighing positions are
`(0, 5e-324, 4)`, three, so the parabola interpolates and the exact fit is the sample, `1`; but
`5e-324/8` is 0, so `m` counted 2 and both near samples were taken as the own position, whose
mean is 0. A random search of 400 cases with a gap of a few subnormals found 2 off by up to 0.5.

## Decision

- The rule counts `q`, the distinct weighing **positions** `p[j]`, and applies where
  `q − 1 ≤ degree`; the rows it fits are those with `p[j] = p[i]`, not `v = 0`. Positions are
  compared as given, so no rounding merges them.
- The least-squares fits are unchanged: `m`, the distinct weighing `v`, still sets the degree
  (ADR 0737), since the rows the rotations see are those of `v`. Where `v` merges positions in a
  least-squares fit, as the line on the case above, the fit of the merged rows is what the
  doubles hold; there the exact line is the mean of the two near samples too.
- Python and C# count in the same order, a position counted when it weighs and differs from the
  last weighing one.

## Consequences

- **Accuracy.** The case above gives `[1, -1, 0.5, 0.25]`, exact. On 400 random cases with two
  positions a few subnormals apart, or one ulp apart, degrees 0 to 2, with and without passes,
  against the exact generator: `3·10⁻¹⁵` of the samples' scale, from `0.5`. The runs of
  ADR 0737 are unchanged: `3.8·10⁻¹⁶` and `7.7·10⁻¹⁴` on random cases, `9·10⁻¹⁵` on clustered
  ones without passes; the extrapolation it records as a limitation is still lost.
- **Parity.** Bit-identical on ADR 0733's 1500 random cases.
- **Vectors.** By the exact generator: `positions_offset_underflows` (the case above),
  `positions_offset_underflows_line` (degree 1, the mean), `positions_tie_and_underflow` (a tie
  at 0 beside `5e-324`: three positions in four rows, so the rule applies though the fit has
  more rows than coefficients) and `positions_weightless_first_of_a_tie` (the first of a tie
  weighing 0 after a pass, the others still counted). The last two were found by a random search
  for inputs that kill the mutants below.
- **Mutants.** Four in each language: the own rows taken from `v = 0`, the rule on `m`, every
  weighing row counted as distinct, and the last position kept whether or not it weighs (C#: the
  count started at 1). All are killed.
