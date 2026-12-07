# ADR 0727: LOWESS where few samples weigh

Status: accepted, 2026-12-07. Amends [ADR 0713](0713-lowess.md). Amended by
[ADR 0730](0730-lowess-rotation-without-hypot.md).

## Context

ADR 0713 fitted each window's line through the weighted mean `m = Σ w_j d_j / W` of the offsets
`d_j = j − i`, taking the line where `c = Σ w_j (d_j − m)² > 0` and the weighted mean where
`c = 0`, meant as "one index holds all the weight". In floating point `m` is rounded. With one
index weighing, at offset `d`, `m = (w·d)/w` is not always `d` (for `d = 3` it differs for about
one weight in six), so `c` is a rounding residue above 0 and the line's slope is a ratio of two
residues. `lowess([39, −57, 2, −3, −3, −3, −1, −1], 5, iterations=1)` returned `−2·10¹⁶` at
index 0 where the fit is `−3`: after the first fit the bisquare gives samples 0 to 2 weight 0,
and sample 4 is at the tricube's edge, so only sample 3 weighs in the first window. C# did the
same. Over 1500 random cases with outliers, against exact rational fits, the worst error was
`1.5·10¹⁴` times the samples' scale.

The same loss comes, more gently, from two weighing indices whose weights differ by more than
the precision: `m` sits within rounding of the heavy one, and its rounding error swamps the
light one's distance from it.

## Decision

- **Which fit.** Decided by the count of indices with weight above 0, not by a rounded `c`: two
  or more give the weighted line, one gives that sample's value (the weighted mean), none gives
  `x[i]` as before. In exact arithmetic this is ADR 0713's rule.
- **How.** The line is the least-squares solution of the rows `√w_j (1, d_j | x[j])`, taken in
  order of `j` and folded into a 2 × 2 triangle by Givens rotations; the value at `i` is the
  intercept. A rotation's error is relative to the rows it combines, so the result does not
  depend on how unequal the weights are, and a row of weight 0 meets the rotation `(1, 0)` and
  changes nothing. Python rotates every window at once, one row position at a time; C# one window
  at a time. Both do the same operations per window, but `hypot` rounded differently in the two
  until ADR 0730.

## Consequences

- Against exact rational fits, the worst error over the same 1500 random cases is `4·10⁻¹⁵` of
  the samples' scale; with robustness weights from 1 down to `10⁻⁴⁰` and exact zeros, `1.1·10⁻¹⁴`.
- Results elsewhere change by rounding only; every earlier vector passes unchanged.
- Speed, corrected by the review of ADRs 0724–0727: Python is faster up to a span of about 300
  and 2 times slower at 1000. C# is 3 to 10 times slower than the weighted sums. ADR 0730 cuts
  that by dropping `hypot`.
- **Vectors.** `lone_weighted_sample` (the case above) and `many_outliers`, from the exact
  generator, which solves the normal equations in rationals and takes the mean where their
  determinant is 0.
- A mutant that defaults the rotation to `(0, 0)` where both entries are 0 survives: every entry
  it multiplies is then 0, so it is equivalent.
