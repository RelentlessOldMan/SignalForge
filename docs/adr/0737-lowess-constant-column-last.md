# ADR 0737: LOWESS at positions rotates the constant column last

Status: accepted, 2026-12-07. Amends [ADR 0733](0733-lowess-positions.md) and
[ADR 0735](0735-lowess-interpolating-fit.md).

## Context

The review of ADRs 0733–0735 found a least-squares fit that ADR 0735's rule does not reach:
degree 2 on four distinct weighing positions, three of them `g` apart.
`lowess([0, 1, 0, 0, 0], 5, iterations=0, degree=2, positions=[-1, 0, g, 2g, 0.5])` was off by
about `ε/g`: `0.05` at the second sample at `g = 10⁻¹⁶` and `0.26` at the last, where the exact
values are `0.833` and `10⁻³²`; at `g = 10⁻¹⁰⁰` the pivot rounded to 0 and the fit at the
second sample was `0`. The exact fit hardly moves with `g`. The rows were
`√w (1, v, v² | x)`, so the fit at the sample, the constant coefficient, came last in
back-substitution, from coefficients that grow as `1/g` and cancel. ADR 0735's "what remains"
had searched close pairs only. The same cancellation cost `ε/g` where the sample's own position
weighs 0 and the fit interpolates.

## Decision

- **Column order.** The rows are `√w (v, …, v^g, 1 | x)`: the constant column last. The fit at
  the sample is then the last coefficient, `b_g/r_gg`, with no back-substitution. The rows are
  formed and rotated in order of `j` as before, with ADR 0730's rotations; Python and C# do the
  same operations in the same order.
- **Lower degrees.** A fit of degree `g` is taken where `m − 1 ≥ g`, `m` the distinct weighing
  `v`, and no pivot is 0. Where the requested degree fails, the next lower degree is rotated
  afresh with the same column order, down to 0, and the sample itself where none holds. A prefix
  of one rotation no longer gives the lower degrees, since the constant column is not first, but
  they are needed only where few positions weigh or a pivot rounds to 0.
- ADR 0735's rule is unchanged and comes first: where `m − 1 ≤ degree` and the sample's own
  position weighs, the fit is the degree 0 fit of the rows there.

## Consequences

- **Accuracy.** The case above is exact to rounding for `g` from `10⁻⁸` to `10⁻¹⁰⁰`. On 300
  random degree 2 cases with a triple `10⁻¹⁸` to `10⁻³` apart among 1 to 10 other positions,
  without passes, against the exact generator: `9·10⁻¹⁵` of the samples' scale, from
  `1.6·10⁻²`. On 200 random uneven cases (degrees 0 to 2, ties, scales `2^±40`):
  `3.8·10⁻¹⁶` without passes, and `7.7·10⁻¹⁴` with them on a degree 1 case that was
  `8.7·10⁻¹⁴` before. In a model of the rotations, the fit where the own position weighs 0 and
  the parabola interpolates goes from `5·10⁻²` to `10⁻¹⁶` at `g = 10⁻¹⁶`.
- **Limitation, a curvature fixed far from the sample.** When robustness passes leave a degree 2
  fit resting on a close triple far from the sample (`6·10⁻¹⁵` apart, `0.23` from it), the
  exact fit extrapolates to `2·10²⁷` on samples of order `10³`. A one-ulp move of a position
  moves it by 1%, and of a sample by `10⁻¹⁵`, yet the double fit, before and after this change,
  is off by order 1. Rows centred at the sample hold the triple's second differences of `v²` at
  about `10⁻²⁸` of `v²`, below a double's rounding. Centring the rows on the cluster, or
  orthogonal polynomials, would be needed.
- **Pivot.** A `v²` pivot that rounds to 0 and stays 0 makes every later rotation of that
  column the identity, so the rotations left are those of the degree 1 fit, to the bit. The
  check on the pivots therefore changes no result found; it is kept for a constant column whose
  pivot rounds to 0, which no search produced. Below `g ≈ 10⁻¹⁵⁴` with four or more distinct
  positions the fit is still the line.
- **Speed.** Python, `N = 10⁵`, span 31, 3 passes, at positions: 1.10 s at degree 1 and 1.37 s at
  degree 2, against 1.30 s and 1.57 s before in the same session. The arrays indexed per
  window are taken once per fit. C# not timed.
- **Parity.** Bit-identical on ADR 0733's 1500 random cases.
- **Vectors.** By the exact generator: `positions_close_triple` (`g = 10⁻¹⁶`) and
  `positions_closer_triple` (`10⁻¹⁰⁰`), failing in both languages before;
  `positions_degree0_fallback`, `positions_rank_deficient` and `positions_none_weighs`, for the
  lower degrees, found by a random search for inputs that kill the mutants below.
- **Mutants.** Eight in each language: the constant column first, the powers of `v` one short,
  the lower degree taken at the requested one, the condition on `m` dropped at the requested
  degree, the fallback's `m − 1 ≥ g` made strict, no degree 0 fallback, no sample where none
  holds, and the pivot check dropped. All are killed except the pivot check, which is
  equivalent as above.
