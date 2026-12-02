# ADR 0690: Spectral variation at a power-of-2 scale

Status: accepted, 2026-12-02. Amends [ADR 0131](0131-spectral-variation.md).

## Context

A probe of the measures that take two records found the faults. It scaled every array argument
of each vector by one power of 2, so the largest was near `2^1023` or `2^−1000`.
`spectral_variation` is one minus a normalized correlation, so it does not depend on either
frame's scale. But its sums of products `d₀d₁w`, `d₀²w` and `d₁²w` left the doubles:

- near `2^1023` the squares overflowed and the result was NaN;
- near `2^−1000` they underflowed to 0, and Python raised `ZeroDivisionError`, which is not
  `ValueError`.

Both languages did this. `spectral_irregularity` already divides its densities by a power of 2
([ADR 0659](0659-spectral-irregularity-scaled.md)).

## Decision

Each frame's densities are divided by `2^e`, where `e` is the exponent of that frame's largest
density. The division is exact, so normal-range results are unchanged to the bit. The power check
runs on the scaled densities.

## Consequences

- Tests in both languages: frames times `2^1015`, times `2^−1000`, and one of each give the
  unscaled value to the bit. All three failed on the old code in both languages.
- Mutants caught:
  - Python: no scaling; scaling the second frame by the first frame's exponent.
  - C#: `e₀ = 0`; `e₁ = e₀`; the second frame unscaled.
- Vectors: the uneven case with its first frame times `2^1020`, and with both frames times
  `2^−1000`, from the exact correlation.
