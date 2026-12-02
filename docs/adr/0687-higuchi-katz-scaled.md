# ADR 0687: Higuchi and Katz dimensions at a power-of-2 scale

Status: accepted, 2026-12-02. Amends [ADR 0330](0330-higuchi-dimension.md) and
[ADR 0334](0334-katz-dimension.md).

## Context

ADR 0686's probe rescaled every vector's samples to near `2^1023` and `2^−1000`. At `2^1023`
`higuchi_dimension` returned NaN in both languages: its curve lengths overflow, and the slope
of `ln L` then takes `∞ − ∞`. `katz_dimension` raised "math domain error" in Python, since
`d/L` was `∞/∞`. In C# `sqrt(1 + Δx²)` overflows already near `2^512`. Near `2^−1000` Higuchi's
steps are subnormal and lose bits, so the slope moves in its last digits.

The Higuchi slope does not depend on scale: `ln L` moves by a constant. The Katz dimension does,
because it measures the index step and the amplitude in the same unit. But `d/L` is unchanged if
both the samples and the unit step are multiplied by the same power of 2.

## Decision

- **`higuchi_dimension`**: when `|e| > 200`, with `e` the exponent of the largest `|x|`, the
  samples are multiplied by `2^−e` first. Records within `2^±200` are untouched, so their results
  are bit for bit as before (the threshold rule of ADR 0655).
- **`katz_dimension`**: when `e > 200`, the samples and the unit step are both multiplied by
  `2^−e`: `L = Σ hypot(2^−e, Δx)`, `d = max hypot(i·2^−e, x[i] − x[0])`. Tiny samples need
  nothing: `L` and `d` tend to `n`, and `D` to 1, correctly.
- C# keeps `sqrt(u² + Δx²)`, with `u = 2^−e` past the threshold. Below it, `u = 1` and the
  results are bit for bit as before.

## Consequences

- Tests in both languages:
  - a 200-sample Higuchi record at `2^1023` and `2^−900` gives exactly the unit-scale slope;
  - Katz at `2^600` and `2^1023` gives the hand value `log10 2 / log10(4/3)`.
- The new tests failed on the old code: 3 in Python, 4 in C#. Katz at `2^600` already passed in
  Python, where `hypot` does not overflow.
- Vectors: Higuchi's twenty mixed samples at `2^1020` and `2^−1060` (exact rationals, logs taken
  from the integers); Katz's hand case at `2^1023`, and four samples at `2^−1000` (`D = 1`).
