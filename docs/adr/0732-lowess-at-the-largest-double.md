# ADR 0732: LOWESS fits within rounding of the largest double

Status: accepted, 2026-12-07. Amends [ADR 0729](0729-lowess-beyond-the-doubles.md).

## Context

ADR 0729 made a LOWESS fit that scales back past the largest double `M` raise. The review of
ADRs 0728–0730 found it raising where the exact fit is `M` itself: `lowess([M]*7, 7,
iterations=0, degree=0)` raised in both languages. The samples scale to `1 − 2⁻⁵³`, and the
rotations round the fit up to 3 ulps either side, so a fit at `1` scales to infinity. Constant
`M` data raised in 133 of 208 (N, span) at each degree, with or without passes. ADR 0729's
"a degree 0 fit … never overflows" was wrong: the weighted mean is within the samples, but its
rounding is not.

## Decision

A fit whose scaled-back value is infinite but whose magnitude is at most `2¹⁰²⁴(1 + 2⁻⁴⁶)`
(tested at the scaled value times `2^(e − 1024)`, which cannot overflow) is `±M`, with the
fit's sign. `2⁻⁴⁶`, about `1.4·10⁻¹⁴`, is above LOWESS's rounding (worst `8·10⁻¹⁵` of scale
against exact fits, at degree 2, ADR 0728) and far below any real extrapolation. A fit further
past still raises.

## Consequences

- Constant `±M` data comes back as `±M` within `10⁻¹⁴` relative, at every N from 2 to 12, span,
  degree and pass count tested, in both languages (tests first; both failed before). A fit can
  also round one ulp below `M`, as anywhere else.
- An exact fit beyond `M` by less than `2⁻⁴⁶` of it is returned as `M` rather than raising: at
  that distance rounding cannot tell them apart.
- ADR 0729's bracket is unchanged: `1.004 M` raises, `0.9916 M` comes back.
- **Vectors.** `lowess.largest_double` (degree 0, span 7) and `largest_double_negative`
  (`−M`, degree 2, span 5, 3 passes), constant data by hand, to `10⁻¹⁴` relative; both failed
  before.
- **Parity.** Python and C# agree to the bit, or raise together, on 2000 random cases near `±M`.
- **Mutants.** Three in each language (the tolerance at 0 or `10³⁰⁰`, the sign dropped): all
  killed.
