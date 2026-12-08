# ADR 0734: LOWESS's rounding at the largest double grows with the span

Status: accepted, 2026-12-07. Amends [ADR 0732](0732-lowess-at-the-largest-double.md).

## Context

ADR 0732 returns `±M` for a fit past the largest double `M` by at most `2⁻⁴⁶` of it, taking
that as LOWESS's rounding. The review of ADRs 0731–0732 found it fixed while the rounding
grows with the span `k`: `lowess([M]*2000, 2000, iterations=0, degree=0)` raised "the fit
exceeds the largest double", in both languages, at every degree, with or without passes.
Measured over constant data `1 − 2⁻⁵³`, degrees 0 to 2, 0 or 3 passes, `N = k` and `k + 7`,
the worst overshoot in units of `2⁻⁵³` is 11 at `k = 10`, 31 at 100, 105 at 1000, 163 at 2000,
257 at 4000 and 473 at 8000: about `3√k` to `5√k`, as a random walk of the rotations' errors.
The a priori bound for Givens QR over `k` rows is linear in `k`. The review also found that no
test or vector told `2⁻⁴⁶` from a looser tolerance: `2⁻³⁰` passed everything.

## Decision

A fit past `M` by at most `2⁻⁴⁶ + k·2⁻⁵²` of it is `±M`; further past still raises. The sum
is exact (`k < 2⁴⁷`), and so is `1` plus it, so both languages compare against the same double.
At small spans it is ADR 0732's tolerance; it is linear in `k`, the a priori bound's order,
and at `k = 8000` it is 34 times the overshoot measured.

## Consequences

- Constant `±M` comes back at spans 2000 and 3000, every degree, with and without passes
  (tests in both languages, which raised before).
- Tested from above: one sample below `M` and six at it, span 6, degree 2, no pass, whose
  exact parabola at 2 is past `M` by `2.0·10⁻¹⁴` of it, raises (tolerance `1.55·10⁻¹⁴` at
  span 6); the same with the first sample nearer `M`, `1.2·10⁻¹⁴` past, returns `M`. Two vectors
  by the exact generator, `just_within_the_rounding` and `just_past_the_rounding`.
- A fit whose exact value is past `M` by less than the tolerance returns `M`; at span 8000
  that is up to `1.8·10⁻¹²` of it. That is the same rounding the computed fit carries anywhere.
- Mutants, in each language: the `k` term dropped (ADR 0732's rule) and the base loosened to
  `2⁻⁴⁴`; both killed. A larger coefficient on `k`, `k·2⁻⁵⁰`, survived until 2026-12-07, when
  the review of ADRs 0733–0735 led to a case at span 200: 199 samples at `M` and the 101st
  lowered, degree 1, no pass, whose exact line at the first is past `M` by `4.7·10⁻¹⁴` of it
  (returns `M`) or `1.2·10⁻¹³` (raises), either side of `5.9·10⁻¹⁴`. Tests in both languages
  and the vector `just_past_the_rounding_long` kill it.
