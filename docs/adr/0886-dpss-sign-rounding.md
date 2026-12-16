# ADR 0886: a DPSS taper whose sign sum is a rounding residue takes the sign of its first half's peak

Status: accepted, 2026-12-15.

## Context

`dpss_tapers` (ADR 0078) fixes each taper's sign so that `Σ v[n] > 0` for even `k`
and `Σ ((N − 1)/2 − n) v[n] > 0` for odd `k`. Those sums fall geometrically with `k`: for
`N = 32`, `NW = 2` they are about 3e-13 of their scale at `k = 18` and 5e-17 by `k = 26`, far
below the accuracy of the values. Their signs were decided by rounding, and Python, C# and the
vector generator (Jacobi rotations) picked different signs for the same taper: a cross-language
differential fuzz (every vector case with its float arguments perturbed, Python's result checked
by the C# runner) found taper 18 of `N = 20`, `NW ≈ 1.36` with opposite signs.

## Decision

- Where the sign sum is at most `1e-12` times the sum of the absolute values of its terms (the
  accuracy the convention gives the values), the sign is the one that makes the largest-magnitude
  value of the first half, `v[0 … ⌈N/2⌉ − 1]`, positive (the first such value on a tie).
  High-order tapers lie at the record's ends, so that value is never near rounding.
- Every taper whose sum is above that bound keeps its sign, bit for bit.
- Densities, F-tests and line removal use the tapers only through products in which the sign
  cancels; only `dpss_tapers`' output changes.

## Consequences

- A taper's sign is the same in both languages and the generator for every taper.
- The vector `dpss_20_nw_1_5_all` changes sign on tapers 16 and 18; `dpss_32_nw_2_all` is new.
