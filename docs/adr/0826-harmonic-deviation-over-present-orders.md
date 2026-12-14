# ADR 0826: Harmonic deviation over the orders present

Status: accepted, 2026-12-14. It amends ADR 0144, from the review of ADRs 0141 to 0160.

## Context

`harmonic_deviation` added the heights of each order into an array of all orders `1..H`, then
summed over the whole array. Two things went wrong, in both languages:

- Near the largest double, duplicate heights of one order passed it: `2^1023` twice at order 1
  gave `nan`.
- The array cost memory in the highest order, not the number of tones. In C#, order
  `int.MaxValue` threw `OutOfMemoryException`. In Python, order `2^40` raised `MemoryError`,
  `1e300` raised NumPy's dimension error, and order `2^31 − 1` would allocate 16 GB.

## Decision

- The heights are divided by `2^(2k)`, `k` half the exponent of the largest height when that
  exponent passes 500, and 0 otherwise. This is exact. The amplitudes then carry a factor
  `2^−k`, which cancels in the ratio.
- An order with no amplitude and no neighbour with one has an envelope of 0, so it adds
  `|0 − 0|`. The sums therefore run only over the orders present and their neighbours inside
  `1..H`, in increasing order. Python keys the orders as Python integers, so any whole float
  order works.
- In C# the result is the old one to the bit wherever the old one was finite, because the
  skipped terms were exact zeros and the order of addition is the same. Python used NumPy's
  pairwise sums before; it now sums in the same order as C#, so results can move by an ulp.

## Consequences

- Two vectors by hand: duplicates totalling `2^1024` at order 1 (1/3), and order `2^31 − 1` (5/6).
- The generator's definition is sparse too, still in exact Fractions.
- Tests in both cover heights times `2^1022` and a huge order (C# `int.MaxValue`; Python `2^40`
  and `1e300`).
