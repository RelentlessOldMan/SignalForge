# ADR 0892: the Itakura-Saito distance when the error powers' ratio leaves the doubles

Status: accepted, 2026-12-15.

## Context

`itakura_saito` (ADR 0217) computes `q/σ_t² − ln(σ_r²/σ_t²) − 1`. Both error powers are
positive and finite, but their ratio can underflow or overflow. For `σ_r² = 2^-1000` and
`σ_t² = 2^100` the ratio is 0. Python then raised `math domain error` and C# returned infinity;
the true distance is `1100 ln 2 − 1`. For `σ_r² = 1e308` and `σ_t² = 2^-1074` the ratio is
infinite and `q/σ_t²` is too, so both languages returned `∞ − ∞`, NaN, where the true distance
is past the doubles, so infinity. A cross-language differential fuzz that set scalar arguments
to extremes such as `5e-324` found it.

## Decision

- Where the ratio is below 2^-1022 (subnormal or 0) or infinite, its logarithm is
  `ln σ_r² − ln σ_t²`. A normal ratio keeps `ln(σ_r²/σ_t²)`, which is more accurate when the
  powers are close. That path is unchanged, bit for bit.

## Consequences

- The distance is finite whenever its true value is, and infinite rather than NaN when it is
  past the doubles.
- New vectors `itakura_saito.tiny_ratio` and `huge_ratio` (by hand), and a test in each language.
