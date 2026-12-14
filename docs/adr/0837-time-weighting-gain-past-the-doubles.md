# ADR 0837: Time-weighting gain past the doubles

Status: accepted, 2026-12-14. From the review of ADRs 0161 to 0170.

## Context

`time_weighting` takes its gain as `1 − α = −expm1(−1/(τ fs))`. When `τ fs` underflowed to 0,
Python raised `ZeroDivisionError`, which is not `invalid_argument`. C# divided by 0 and gave a
gain of 1, the right answer, since `α = exp(−1e400)` is 0. When `τ fs` overflowed to inf, both
languages gave a gain of 0. At `τ = 1e300`, `fs = 1e10` the gain is `1e-310`, a subnormal
double, not 0.

## Decision

When `τ fs` is not a positive finite double (C#: not normal), both languages take the exponent
as `−1/τ/fs`. Every product that stays a normal double keeps `−1/(τ fs)`, so all other results
are unchanged bit for bit.

A subnormal `τ fs` takes either path to the same gain: its reciprocal is at least `4.5e307`, so
the gain is 1. Python tests `0 < τ fs < inf` and C# tests `IsNormal`; they agree.

## Consequences

- 2 vectors: `tau_fs_underflows` (the output is `|x|²`) and `tau_fs_overflows` (first output
  `9e-310`). The generator takes `1 − α` from its series when `1/(τ fs)` is below `1e-20`,
  because at 50 digits `1 − exp(−x)` rounds to 0 there.
- A Python and a C# test each fail on the old code. Mutants 5 of 5.
