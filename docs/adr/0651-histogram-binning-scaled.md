# ADR 0651: Equal-width histograms scale samples near the top of the doubles

Status: accepted, 2026-11-30. Amends ADRs [0348](0348-distribution-entropy.md),
[0352](0352-auto-mutual-information.md), [0353](0353-renyi-entropy.md) and
[0356](0356-tsallis-entropy.md).

## Context

Distribution entropy, auto mutual information, Rényi entropy and Tsallis entropy bin a value
at `min(B − 1, floor((v − lo)·B/(hi − lo)))`. A parity probe with one sample set to 1e308
found that `(v − lo)·B` overflowed: Python cast `inf` to a negative integer and NumPy's
`bincount` raised `ValueError`, while C# put every overflowing value in the top bin and returned
a wrong entropy. With samples of both signs near ±1e308, `hi − lo` itself overflows, and so do
distribution entropy's distances. None of these measures depends on the scale of the samples.

## Decision

When the largest sample magnitude is at least `2^1000`, the samples are multiplied by `2^−24`
before anything else is formed (distribution entropy: before the distances). After that,
magnitudes are below `2^1000`, ranges and distances below `2^1001`, and `(v − lo)·B` below
`2^1021` for every allowed `B` (at most 1 000 000 < `2^20`). Scaling by a power of 2 commutes
with rounding, so every bin index is the one the exact arithmetic would give at the original
scale. The only exception is samples below about `2^−1050`, which lose bits; next to a range of
at least `2^1000` they are too small to move a value across a bin edge.

## Consequences

- No result changes for samples below `2^1000`.
- Eight new vectors, two per measure, each an existing hand-checked case with the samples
  times the power of 2 that puts the largest magnitude in `[2^1023, 2^1024)`: same bins, same
  value. All 8 failed in both languages before the change.
- Mutation checks: scaling by `2^−1` instead failed 8 cases in Python and 7 in C#; not scaling
  distribution entropy's samples failed its 2.
