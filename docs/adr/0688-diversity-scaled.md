# ADR 0688: Diversities of shares at a power-of-2 scale

Status: accepted, 2026-12-02. Amends [ADR 0563](0563-hill-number.md),
[ADR 0565](0565-patil-taillie-diversity.md), [ADR 0566](0566-renyi-diversity.md) and
[ADR 0568](0568-tsallis-diversity.md).

## Context

ADR 0686's probe rescaled every vector's samples so the largest is near `2^1023`. The Hill
number, the Rényi, Tsallis and Patil–Taillie diversities, and the measures built on them (Hill,
Rényi and Tsallis evenness, the Sharma–Mittal diversity) failed in both languages. Their total
`S` overflowed to `+∞`, so every share was 0. Python then raised "math domain error" or returned
`−∞·0`; C# returned NaN or a wrong value. The shares `xᵢ/S` do not depend on scale, and the other
share measures (the Simpson index and its relatives) already divide by the largest value first.

## Decision

These four functions multiply the values by `2^−e` before the total, with `e` the exponent of
the largest value: Python's `_by_power_of_2` (ADR 0629), C#'s `ScaledByPowerOf2`. The scaling is
exact. In the normal range the total and every share are bit for bit as before, so existing
results do not change. A value more than `2^1074` below the largest can drop to 0 when scaled;
its share was already below the smallest double.

## Consequences

- Tests in both languages: fourteen calls across the eight functions on twelve dyadic values,
  times `2^1023` and `2^−1060` (subnormal), give exactly the unscaled value. At `2^1023` 13 of
  them failed on the old code in each language. Order 0, a count, and the subnormal record
  already agreed.
- Mutants: removing the scaling from any one of the four functions fails the test, in both
  languages.
- Vectors: `[1, 1, 2]·2^1022`, total `2^1024`, with hand values: the Hill number `8/3` and the
  Rényi diversity `ln(8/3)` at order 2, and `5/8` for the Tsallis diversity at order 2 and the
  Patil–Taillie diversity at `β = 1`.
