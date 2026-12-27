# ADR 1012: Lomb-Scargle of equal values

Status: accepted, 2026-12-27.

## Context

The generalized form computes `⟨yc⟩ = Σ wₙyₙcₙ − (Σ wₙyₙ)(Σ wₙcₙ)`. For equal values that is 0,
but the two products round differently, and a residual of about 1e-16 is left. Two cases go
wrong, in both languages:

- **Standard, with uncertainties.** `⟨yy⟩` rounds to a tiny positive number as often as to 0.
  The check `⟨yy⟩ > 0` then passes, and `p` is noise. With σ = (1, 2, 3), `[3.0] * 3` gave
  `[2.3e-16, 1.0e-15]`, where it should have raised as it does without weights.
- **Power, near the top of the doubles.** The residual is rescaled by `2^(2e)`. The deep review
  of the spectral module found that `[4e300] * 3` gave `+inf` at 0.7 Hz in Python, and at both
  frequencies in C#, where the power is 0.

The multiterm form already raised for equal values in the standard normalization. Its weighted
power normalization still left residuals, 5.7e-63 at 3.0.

## Decision

Values that are all equal (after the scaling of ADR 0650, which keeps equality) are fitted
exactly by the constant. In the generalized and multiterm forms:

- the standard normalization raises, as for `⟨yy⟩ ≤ 0`;
- the power normalization returns 0 at every frequency, with no sum taken.

The classic form already gave exactly 0 for these inputs, and is unchanged. So are values that
are not all equal.

## Consequences

- A test in each language covers four values (3, 0.1, 1/3 and 4e300), each with no
  uncertainties and with two sets of them. It checks both normalizations, for the generalized
  form and for multiterm with 1 and 2 terms. Both languages failed before.
- New vectors:
  - `generalized_lomb_scargle.standard_constant_weighted`, `power_constant_weighted` and
    `power_constant_near_the_top`;
  - `lomb_scargle_multiterm.power_constant_weighted`.
- Mutants: 6 of 6. In each language, one drops the new standard check, and two drop the
  early return of 0.
