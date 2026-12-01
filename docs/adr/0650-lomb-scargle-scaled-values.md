# ADR 0650: Lomb-Scargle divides its values by a power of 2 first

Status: accepted, 2026-11-30. Amends ADRs [0059](0059-lomb-scargle.md),
[0081](0081-generalized-lomb-scargle.md) and [0103](0103-multiterm-lomb-scargle.md).

## Context

The classic, generalized and multiterm Lomb-Scargle forms square sums of the values. A
parity probe with one value set to ±1e308 found Python raising `OverflowError` (a float
`** 2`) in all three and in the bootstrap, where C# gave inf or NaN. The standard
normalization does not depend on the scale of the values, so its true value was finite.
The power normalization scales with the square of the values, so its true value can be
past the doubles, and then it is `+∞`.

## Decision

Once the arguments are checked, `values` is multiplied by `2^−e`, with `e` the exponent of
the largest magnitude (`2^e ≤ max |y| < 2^(e + 1)`; `e = 0` when every value is 0). The
scaling is exact, so the standard normalization is unchanged up to rounding. The power
normalization is multiplied back by `2^(2e)` with `ldexp` (C# `Math.ScaleB`): exact, `+∞`
past the doubles, and never forming `2^e · 2^e` on its own, which could overflow when the
result does not. The bootstrap calls the classic form, so it needs no change of its own.

## Consequences

- Results can differ from the old ones in the last bits. Every existing vector still passes
  in both languages.
- Eight new vectors, each an existing hand-checked case with its values times `2^k`:
  - `huge_standard` (`k = 1020`, same values), in each of the three: failed in both
    languages before the change;
  - `overflowing_power` (`k = 1020`, `+∞` at the bins that are not 0), classic and
    generalized: failed in Python;
  - `large_power` (`k = 500`, values times `2^1000`, absolute tolerance scaled with them),
    in each of the three: guards the rescaling.
- Mutation checks, in each language: rescaling by `2^e` failed 14 cases; leaving the values
  unscaled failed the 3 `huge_standard` cases (5 in Python, with the overflowing ones).
