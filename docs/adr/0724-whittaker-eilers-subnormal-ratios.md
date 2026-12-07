# ADR 0724: Whittaker–Eilers weights, subnormal square-root ratios

Status: accepted, 2026-12-03. Fixes the limitation recorded in
[ADR 0723](0723-whittaker-eilers-weights-review.md).

## Context

ADR 0721 solves `[S; D_d]t = [Sy; 0]`, `S = diag(√(w/λ))`, by Givens rotations. Where `√(w/λ)`
falls below `2^−1022` it is subnormal and keeps only part of its 53 bits, and so do the products
the rotations form from it. ADR 0723 measured the loss: `2·10⁻⁸` at order 1 for the weighted mean
`37/21`, more where the trend extrapolates.

## Decision

- **Scale the system, not the weights.** The least-squares solution of `[S; D_d]t = [Sy; 0]` is
  unchanged when both blocks are multiplied by the same `2^k`. Each `√(w/λ)` is computed as
  `m·2^e` with `m` from `1/√2` to `2`, as before, and `k = max(0, 900 − max(top, 5))`, `top` the
  largest `e` among the weights above 0. The difference rows become `2^k·(−1)^(d−j) C(d, j)` and
  the `S` rows `m·2^(e+k)`, both exact. Scaling the weights and `λ` together would not help, as
  ADR 0723 noted: their ratio is what is subnormal.
- **Every `S` entry is now normal.** The doubles' weights span at most `2^2098`, so the `√(w/λ)`
  span at most `2^1049`, and none is below `2^−1049`. With `5 ≤ top ≤ 900` the smallest scaled
  entry is at least `2^−149` and the largest below `2^901`; with `top < 5`, `k = 895` and the
  smallest is at least `2^−154`; with `top` from 900 to 1000, `k = 0`, the smallest is at least
  `2^(top − 1049)` and the largest below `2^1001`. The difference rows are below `2^906`
  (`C(12, 6) < 2^10`), so the rotations' sums stay finite. (Corrected by the review of
  2026-12-07, which found the earlier text said `k = 0` above 895 and the largest below `2^901`
  for every `top`; no result changes.)
- **No cosine or sine is formed.** A rotation with `ρ` far above one of its entries has a cosine
  or sine below the normal doubles, which would lose bits again. Each product `p·x/ρ` divides its
  larger factor by `ρ` first, so the quotient is normal unless the whole product is negligible
  against the other term.
- **The too-large rule is unchanged.** It raises when `top` is above 1000, now tested before the
  rotations rather than per weight; C# still names `weights`.

## Consequences

- **Accuracy.** ADR 0723's case is now `37/21` to `10⁻¹⁶` in both languages; its extrapolations
  (`n = 40`, the last `d` weights `5·10⁻³²⁴`, `λ` the largest double) match exact solves to
  `10⁻¹³` of their size at orders 2 and 3. ADR 0721's table and 120 random cases are unchanged to
  rounding (worst `1.2·10⁻¹²` against `7.6·10⁻¹³`, both rounding on different paths); 150 cases
  with weights and `λ` at random powers of 2 across the doubles: worst `10⁻¹²`. Not to the bit
  with the previous version: the products round differently.
- **Cost.** One `ldexp` per weight and a comparison per product; the order is unchanged.
- **Tests.** Both languages check the mean case; Python checks the extrapolations at orders 2 and
  3 against exact solves (all three failed before) and both the largest allowed `√(w/λ)`,
  `√2·2^1000`, and the next exponent, which raises.
- **Vectors.** Four cases from exact solves or by hand: `weighted_subnormal_ratios` (failed
  before), `weighted_subnormal_extrapolated` (order 2, a line, which passed before),
  `weighted_largest_ratio` and the error case `weights_just_too_large`.
