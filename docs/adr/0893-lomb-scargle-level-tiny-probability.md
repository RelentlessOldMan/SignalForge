# ADR 0893: the Lomb-Scargle false-alarm level at a tiny probability

Status: accepted, 2026-12-15.

## Context

`lomb_scargle_false_alarm_level` (ADR 0082) computes the single-frequency probability
`P₁ = −expm1(log1p(−p)/M)`, then `z = −expm1(2·log(P₁)/(N − d))`. For a subnormal `p` and
`M > 1`, `P₁` rounds to 0. Python then raised `math domain error` and C# returned 1. The true
level is below 1 once `N` is large: for `p = 2^-1074`, `M = 4` and `N = 2155` it is exactly
1/2. A cross-language differential fuzz that set scalar arguments to extremes such as
`5e-324` found it.

## Decision

- Where `P₁` is below 2^-1022 (subnormal or 0), `log P₁` is `log p − log M`. `P₁ = p/M` to
  within a relative `p`, at most `M·2^-1022`, far below rounding. A normal `P₁` keeps the old
  path, bit for bit.

## Consequences

- The level is accurate for every probability above 0.
- New vectors `lomb_scargle_false_alarm_level.tiny_probability` and
  `tiny_probability_many_frequencies` (by hand), and a test in each language.
