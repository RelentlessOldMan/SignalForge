# ADR 0748: The LOWESS span from a fraction of the samples

Status: accepted, 2026-12-07.

## Context

`lowess` takes an integer span (ADR 0713). Cleveland's LOWESS is usually given a fraction `f` of
the samples instead, and turning `f` into a count is where implementations differ: the double
`0.3` is `0.29999999999999998889…`, so a plain `floor(0.3·10)` in exact arithmetic is 2, not the
3 a caller means. Common practice adds a small allowance before truncating.

## Decision

- A separate function, not a second meaning of `span`: Python `lowess_span(fraction, length)`,
  C# `Dsp.LowessSpan(fraction, length)`, returning the integer span to pass to `lowess`. `lowess`
  is unchanged, and the caller sees the count that is used.
- The span is `floor(f·n + 2⁻²³)` in exact arithmetic on the double's exact value, then at least
  2 and at most `n`. The allowance `2⁻²³ ≈ 1.2·10⁻⁷` is a power of 2, so the rule is exact and
  the same in both languages: Python on the double's integer ratio, C# on its mantissa and
  exponent in `UInt128` (`m·n < 2⁸⁴`; below `2⁻⁶⁷` the fraction gives less than 1 for any `n`
  below `2³¹`, so 2). The allowance is our own choice; it is far above the error of writing a
  decimal fraction as a double (`n·2⁻⁵³` relative), and far below the gap to the next count.
- **The rules.** `fraction` real, finite, above 0 and at most 1; `length` an integer, at least 2.
  Anything else is `invalid_argument`.

## Consequences

- `0.3` of 10 is 3, `0.25` of 10 is 2 (exactly 2.5), `0.01` of 10 is 2 (the least span).
- A fraction whose product is within `2⁻²³` below an integer counts as that integer, even when
  the caller meant the fraction exactly; `f·n` exactly `2⁻²³` below counts too.
- Vectors: `lowess_span.json`, 27 cases from exact rationals, including the allowance's edges.
- Mutants: 15 of 18 killed. The other three were equivalent: a cap at `n` (never binds, since
  `f ≤ 1`) and C#'s subnormal branch (every subnormal gives 2) were removed; C#'s cut at
  `2⁻⁶⁷`, kept so the sum fits `UInt128`, gives the same result anywhere from about `2⁻³²` down.
