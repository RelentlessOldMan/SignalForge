# ADR 0733: LOWESS at positions

Status: accepted, 2026-12-07. Amends [ADR 0713](0713-lowess.md) and
[ADR 0728](0728-loess-degree.md).

## Context

LOWESS took its samples at `0, 1, …, N − 1`. Cleveland's smoother is defined on an abscissa:
each window is the `k` nearest positions, and the weights are tricubes of the distances. Status
listed it as not built ("An abscissa is not").

## Decision

- **Argument.** `lowess(samples, span, *, iterations=3, degree=1, positions=None)` and a C#
  overload `Dsp.Lowess(samples, positions, span, iterations = 3, degree = 1)`. Positions are
  real, finite and nondecreasing, one per sample; ties are allowed. Without them the samples are
  at their indices and the computation is unchanged, to the bit.
- **Window.** Cleveland's sliding rule: sample `i`'s window starts at `l`, moved right from the
  previous sample's start while `p[i] − p[l] > p[l + k] − p[i]`, so a tie stays left. At
  `0, …, N − 1` this is the uniform window. `h` is the larger of `p[i] − p[l]` and
  `p[l + k − 1] − p[i]`, and `w_j = δ_j (1 − (|d_j|/h)³)³` with `d_j = p[j] − p[i]`; where
  `h = 0` (every position in the window tied) every sample weighs `δ_j`. The two distances in the
  rule add to at most `2M`, so at most one overflows, and infinity compares with the other as
  the exact distance would. A window whose width overflows takes its offsets and `h` at half
  scale, which leaves `|d|/h` unchanged.
- **Rows.** `√w_j (1, v, v² | x[j])` with `v = d_j/s`, `s` the largest `|d_j|` that weighs, so
  `|v| ≤ 1` and 1 is reached however close the positions are. A row of weight 0 takes `v = 0`:
  its `d/s` can overflow, and `0·∞` would make it NaN. The rotations are ADR 0730's; an entry
  whose square underflows there is below the rounding of its column, since that column holds
  the weighing `|v| = 1`.
- **Degree.** `min(degree, m − 1)`, `m` the number of distinct `v` that weigh, so tied positions
  count once; and below any pivot that rounds to 0.
- The robustness passes, the scaling of the samples, and ADRs 0729 and 0732 at the largest
  double are as before. Python and C# do the same operations in the same order.

## Consequences

- **Accuracy.** Against exact rational fits on 400 random cases (uneven positions with ties,
  scales `2^±40`, outliers): `8.6·10⁻¹⁶` of the samples' scale without passes, `5.7·10⁻¹⁵` with
  them. Positions at the indices agree with the uniform path to `10⁻¹³`.
- **Limitation, degree 2 at close positions** (fixed where the fit interpolates by
  [ADR 0735](0735-lowess-interpolating-fit.md), and in least squares by
  [ADR 0737](0737-lowess-constant-column-last.md)). When degree 2 rests on exactly three distinct
  weighing positions, two of them `g` apart as a fraction of the spread, the error is about
  `4ε/g`: `3.7·10⁻¹³` at `g = 10⁻⁴`, `1.6·10⁻⁵` at `10⁻¹²`, and order 1 at `10⁻²⁰`, where
  the exact parabola interpolates. The coefficients grow as `1/g` and back-substitution cancels
  them; QR is only row-wise backward stable. With 11 distinct weighing positions and the same
  pair, the error stays below `2·10⁻¹⁵`. Below `g ≈ 10⁻¹⁵⁴` the pivot rounds to 0 and the fit
  is the line. A random search also found degree 2 fits over positions spanning 150 orders of
  magnitude off by order 1, where a one-ulp change in the inputs moves the exact fit by about
  as much.
- **Robustness at the edge.** A bisquare weight that is 0 in exact arithmetic (`|u| = 1`) can
  round to about `10⁻³²`. That sample then counts as weighing, and can lift the degree. The
  exact fit is discontinuous there, and the uniform path has the same edge (ADR 0727).
- **Speed.** Python, `N = 10⁵`, span 31: 1.1 s at positions against 0.8 s uniform at degree 1,
  and 1.3 s against 1.0 s at degree 2.
- **Parity.** Python and C# agree to the bit on 1500 random cases: gaps scaled by `10^±300`,
  positions scaled by `2^−1070` to `2^1000` and spread over `±M`, and samples scaled by
  `2^±1000`. The first run found C# raising and both languages differing where a weightless row's
  `d/s` overflowed; the `v = 0` rule above fixed it (tests first, a vector).
- **Vectors.** By the exact generator, whose windows come from the sliding rule in rationals,
  asserted equal to the uniform windows for `N` from 2 to 13: `positions_hand`,
  `positions_degree0_hand`, `positions_ties`, `positions_uneven`, `positions_uneven_no_pass`,
  `positions_degree2`, `positions_degree0`, `positions_outlier`, `positions_clustered`,
  `positions_clustered_degree2`, `positions_across_the_doubles`,
  `positions_across_the_doubles_wide`, `positions_tiny`, `positions_weightless_far` and
  `positions_tied_pairs_passes`; and three bad arguments.
- **Mutants.** Nine in Python and ten in C#: the half-scale offsets dropped, `v = d`, `v`
  taken on weightless rows, every weighing row counted, the pivot cap dropped, the degree cap
  at `m`, `h = 0` unguarded, the distinct count's start (C#) or update (Python), the half-scale
  test inverted (C#), and the tie rule. All are killed except the tie rule, which is
  equivalent: at `p[i] − p[l] = p[l + k] − p[i]` the sample that differs between the two
  windows is at distance `h` and weighs 0. Half-scale distances in the sliding rule were tried
  and removed as dead code (the overflow argument above).
