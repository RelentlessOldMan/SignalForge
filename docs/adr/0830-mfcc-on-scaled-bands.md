# ADR 0830: MFCC on scaled bands

Status: accepted, 2026-12-14. It amends ADR 0157, from the review of ADRs 0141 to 0160.

## Context

`mfcc` summed the band energies `E = W·P` as given, in both languages. Near the largest double a
product or a band sum passed it, so its log was `inf`. The DCT then refused it as "samples must
be finite", though `ln E` is about 710. For example, `mfcc([2^1023, 2^1023], [[1, 1], [1, 0]], 2)`
raised, and so did the same bands from weights `2^1023`.

## Decision

- The weights are divided by `2^sw` and the power by `2^sp`, exactly. Each exponent is its
  array's largest value's exponent when that passes 250, and 0 otherwise. No product then passes
  `2^502`, and no band sum passes the doubles.
- `ln(max(E, floor))` becomes `max(ln E' + (sw + sp)·ln 2, ln floor)`. `ln` is monotone, so the
  two are equal, and inside the band the results are the old ones to the bit.
- A band of 0 has a log of `−inf`, so it takes the floor, as before.
- Small values are not scaled up. A product below the doubles loses at most `2^−1075`, and a
  band small enough for that to matter is far below any floor a caller can give (the smallest
  is `2^−1074`). The log's change is invisible.
- C# now checks every filterbank row before any band sum. It already checked them in the same
  place, before the logs, so no error changes.

## Consequences

- Two vectors in decimal: `huge_power` and `huge_weights`.
- Tests in both languages check them.
- `c_1` there is a difference of two logs near 709, so its tolerance stays at `1e−12`
  absolute.
