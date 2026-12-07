# ADR 0730: LOWESS rotations without hypot

Status: accepted, 2026-12-07. Amends [ADR 0727](0727-lowess-lone-weight.md).

## Context

ADR 0727's Givens rotations took `r = hypot(a, b)`. The review of ADRs 0724–0727 found two
costs. **Speed:** C# LOWESS became 3 to 10 times slower than the weighted sums it replaced
(N = 10⁵ at one core: span 10, 0.08 s to 0.29 s; span 300, 0.51 s to 5.3 s), and Python slower
at wide spans. ADR 0727 said only "Python is faster". **Parity:** NumPy's `hypot` and .NET's
`double.Hypot` round differently, so the languages differed by up to `1.7·10⁻¹⁵` of scale though
they do the same operations.

## Decision

Both languages take `r = √(a² + b²)`, then `c = a/r`, `s = b/r`, `(1, 0)` where `r = 0`.

This is safe without `hypot`'s scaling. The samples are scaled to below 1. Each row is
`√w (1, d, d²)`, where `w` is a tricube times a bisquare. The bisquare is 0 or at least about
`2⁻¹⁰⁶`, since `1 − u²` is at least `2⁻⁵³` when it is not 0. The tricube is 0 or at least about
`2⁻¹⁵⁹`, by the same argument. So every nonzero `w` is above `2⁻²⁶⁵`. Every `|d|` is below
`2³¹`, so a squared entry or a sum of them lies between `2⁻²⁶⁵` and about `2¹⁵⁵`: well inside the
doubles. Cancelled residues can underflow when squared, but they are then negligible beside the
diagonal entry they are added to. In the first column that entry is at least `√w` of the
window's centre, or the window gives `x[i]`; in the `d` and `d²` columns, where the centre's row
is 0, it comes from a second or third weighing row, about `√(min w)` or more (corrected by the
review of ADRs 0728–0730; the conclusion holds).

Blocking the windows of C# so that their latencies overlap was tried and gained 10%. It was not
kept.

## Consequences

- **Speed, N = 10⁵, 3 passes, one machine:**
  - C#: span 10 0.20 s, span 300 2.9 s. That is 1.8 times faster than with `hypot`, but still 2.5
    to 6 times the weighted sums: the cost of three square roots and four divisions per row.
  - Python: 0.53 s, 6.7 s and 17.6 s at spans 10, 300 and 1000.
- **Parity:** Python and C# now agree to the bit. That holds on 1486 random cases from the
  review's probe, and on 900 more at degrees 0, 1 and 2 with outliers. Only C# changed:
  Python's results are the same to the bit as with `np.hypot` (review of ADRs 0728–0730, 2000
  random cases).
- **Accuracy:** against exact rational fits it is unchanged: `1.1·10⁻¹⁵` of scale at degree 0,
  `8·10⁻¹⁵` at degree 2. Every vector passes unchanged.
- **Tests:** no new test. This changes speed and rounding, not behaviour. A mutant that scales
  `r` by `1 + 2⁻⁴⁰` is killed in both languages.
