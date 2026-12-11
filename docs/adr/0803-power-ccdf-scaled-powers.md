# ADR 0803: The power CCDF counts powers of the scaled record

Status: accepted, 2026-12-11. It amends [ADR 0119](0119-power-ccdf.md) and closes a limitation
of [ADR 0632](0632-signal-energy-measures-scaled-first.md), from the review of ADRs 0119 to
0140.

## Context

`power_ccdf` formed `|x|²` and its mean from the samples as given. ADR 0632 scaled the record for
`power_ccdf_level` but left `power_ccdf` alone, because it returns the mean power itself, and
that is out of range when the squares are. The counts came out wrong as a result:

- Samples near `10²⁰⁰` gave infinite powers and an infinite mean, and no power is above an
  infinite threshold: `[10²⁰⁰, 10²⁰⁰, 2·10²⁰⁰]` above 0 dB gave 0, not 1/3.
- Powers that are doubles but whose sum is not did the same: `[10¹⁵⁴, 10¹⁵⁴, 10¹⁵⁴,
  1.2·10¹⁵⁴]` gave 0, not 1/4, though the mean was a double.
- Samples near `10⁻¹⁷⁰` squared to 0 and were rejected: "the mean power must be positive".

## Decision

- **Count the scaled powers.** The powers and their mean are those of `x·2^−e`, with `e` the
  exponent that brings the largest real or imaginary magnitude into [1, 2), as for
  `power_ccdf_level`. Each count compares a power with the mean times `10^(L/10)`, a ratio, so
  a power of two on both changes nothing. Where no power over- or underflowed before, every
  number is the old one times `4^−e` exactly, and the counts are the old counts.
- **The mean power rounded into the doubles.** `mean_power` is the scaled mean times `4^e`: `+∞`
  past the doubles, and subnormal or 0 below them. Rejecting such a record would throw away
  counts that are right; returning the mean in other units would break the result type.
- **Only an all-zero record** has no positive mean, so only it is rejected.

## Consequences

- **Vectors.** By hand: the real and complex counting cases times `2⁶⁰⁰`, `2⁻⁶⁰⁰` and `2⁷⁰⁰`,
  with the same counts and the mean `inf` or 0; and four powers of `2¹⁰²²`, `2¹⁰²²`, `2¹⁰²²`
  and `2.25·2¹⁰²²`, whose sum leaves the doubles but whose mean does not.
- **Tests.** In both languages, the counts on 500 complex Gaussian samples are unchanged at
  scales from `2⁻⁵⁶⁰` to `2⁵²⁰`, and the mean is the base mean times `4^k`.
- **Python.** `_instantaneous_power` now always scales and also returns `e`.
