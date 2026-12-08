# ADR 0735: LOWESS takes an interpolating fit at the sample's own position

Status: accepted, 2026-12-07. Amends [ADR 0733](0733-lowess-positions.md).

## Context

ADR 0733 recorded a limitation of LOWESS at positions: where degree 2 rests on exactly three
distinct weighing positions, two of them `g` apart as a fraction of the spread, the fit lost
about `4ε/g`, and was off by order 1 at `g = 10⁻²⁰`. The same loss came through a slight row: a
far sample weighing `2.7·10⁻²⁶` left the fit `4·10⁻⁹` from the exact one, the gap being the
tricube's, not the positions'. In every case found the fit interpolates: with `m` distinct
weighing positions and `degree ≥ m − 1`, the exact local polynomial passes through the weighted
mean of the samples at each position, so at the sample's own position it is the weighted mean
there. The rotations of every row reach it only through coefficients that grow as `1/g` and
cancel.

## Decision

Alongside the rotations of the full rows, the rows at the sample's own position (`v = 0`) are
rotated alone, as a degree 0 fit: `√w_j (1 | x[j])`, by the same `Givens`, in order of `j`.
Where `m − 1 ≤ degree` and that fit has weight (`r₀ > 0`), the fit is `b₀/r₀`. Otherwise it is
as before: the degree capped by `m − 1` and by a pivot rounded to 0, then back-substitution.
This covers a pivot rounded to 0 as well, as long as the positions number no more than the
coefficients. The uniform path is unchanged, to the bit: its positions are a unit apart, but a
robustness weight near 0 could still make a slight row there. Measured after: nothing past
`7·10⁻¹⁵` of scale against the exact generator, at the bisquare's edge included (status,
2026-12-07).

## Consequences

- The fits of ADR 0733's limitation are now exact to rounding: `[1, 2, 0, 5]` at positions
  `0, g, 0.5, 1` for `g` from `10⁻²` to `10⁻²⁰⁰`, and the slight row's case. Against exact fits
  on ADR 0733's 400 random cases: `8.6·10⁻¹⁶` of scale without passes (as before),
  `2.8·10⁻¹⁵` with them (from `5.7·10⁻¹⁵`).
- **What remains** (a close triple in least squares, and the own position weighing 0, fixed by
  [ADR 0737](0737-lowess-constant-column-last.md)). Where the fit is a least-squares one
  (`m > degree + 1`), a close pair
  costs little: a random search of 900 cases with one pair `10⁻⁴` to `10⁻¹²` apart found
  `5·10⁻¹⁴` at most, but for ill-conditioned ones. The worst, `10⁻³` on a fit extrapolating to
  `2·10⁷` after a pass, moves by `0.03` under a one-ulp change of a position. Where a sample's
  own position does not weigh (a robustness weight of 0), an interpolating fit is evaluated
  between positions, and is as ill-conditioned as the positions make it. Below `g ≈ 10⁻¹⁵⁴`
  with four or more distinct positions the pivot still rounds to 0 and the fit is the line.
- **Speed.** Python, `N = 10⁵`, span 31: 1.1 s at degree 1 and 1.45 s at degree 2 at positions,
  against ADR 0733's 1.1 s and 1.3 s timed in an earlier session, not side by side (corrected
  2026-12-07; it said "as before"). ADR 0737 timed it side by side.
- **Parity.** Bit-identical on ADR 0733's 1500 random cases.
- **Vectors.** `positions_close_pair` and `positions_slight_far_weight`, by the exact
  generator, both failing in both languages before; `positions_pivot_rounded_to_zero`, the
  exact fit at degree 1, which the pivot cap gives where the exact parabola is the samples.
- **Mutants.** Five in each language: the rule at `m − 1 < degree`, without `r₀ > 0`, without
  the condition on `m`, every row in the degree 0 fit, the wrong sample in it; all killed.
