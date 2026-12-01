# ADR 0652: The Lomb-Scargle frequency grid scales times near the top of the doubles

Status: accepted, 2026-11-30. Amends ADR [0062](0062-lomb-scargle-significance.md).

## Context

`lomb_scargle_frequencies` forms `T = max(t) − min(t)`, the default `f_max = N/(2T)` and
`Δ = 1/(oversampling·T)`. A parity probe with a time near 1e308 found `2T` overflowing, so the
default `f_max` rounded to 0: Python raised "must be positive" and C# returned an empty grid,
where the true grid has `⌊N·oversampling/2⌋` frequencies. `T` itself overflows with times of
both signs near ±1e308, and `oversampling·T` overflows when the product passes the doubles
even though `Δ` (subnormal) and the grid are representable: both languages then rejected a
valid grid as having more than 10⁷ frequencies.

## Decision

With `e_t` the exponent of the largest time magnitude and `e_o` that of `oversampling`
(`2^e ≤ |x| < 2^(e + 1)`), `s = max(0, e_t − 1019, e_t + e_o − 1014)`. The grid is formed from
`min(t)·2^−s` and `max(t)·2^−s`, with `max_frequency·2^s` (`+∞` past the doubles, which then
reports more than 10⁷ frequencies, as it should), and each frequency is multiplied by `2^−s` at
the end. Scaling by a power of 2 commutes with rounding, so `K` is unchanged wherever nothing
overflowed before, and so are the frequencies, except that one in the subnormal range can be one
unit of the last place away from the correctly rounded value. After scaling, `T < 2^1022` and
`oversampling·T < 2^1018`. The `e_t − 1019` term matters only when `oversampling`
is below `2^−5`.

## Consequences

- Five new vectors, each failing in both languages before: `huge_times` (default `f_max`,
  `2T` overflows), `overflowing_span` (`T = 2^1024`), `oversampling_span_overflows`,
  `huge_oversampling` (`oversampling = 2^1000`, `T = 2^30`) and
  `overflowing_span_small_oversampling` (`oversampling = 2^−10`, `T = 2^1024`), expected values
  rounded once from exact rationals.
- Mutation checks: dropping either exponent term failed one case in each language; not scaling
  the frequencies back (Python) or the times (C#) failed all five.
