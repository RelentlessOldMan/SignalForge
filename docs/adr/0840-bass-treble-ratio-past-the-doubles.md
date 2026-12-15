# ADR 0840: Bass and treble ratio past the doubles

Status: accepted, 2026-12-14. From the review of ADRs 0161 to 0180.

## Context

`bass_ratio` is `(T125 + T250)/(T500 + T1000)` and `treble_ratio` is
`(T2000 + T4000)/(T500 + T1000)`. Each time is finite, but a sum of two can pass the doubles.
In both languages, six times of `1e308` gave nan where the ratio is 1. A numerator past the
doubles gave infinity where `1e308` is right, and a denominator past the doubles gave 0 where
`1e-308` is right.

## Decision

When either sum is infinite, both sums are taken from the halved times:
`(a/2 + b/2)/(c/2 + d/2)`. That is the same ratio. The halves are exact whenever the result can
differ from the plain sums: a sum past the doubles needs a time of at least `2^1023`, and the
other sum is either at least `2^-1021` (so its halves are exact too) or small enough that the
ratio is infinite or 0 either way. Ordinary times take the plain sums, so their results are
unchanged.

## Consequences

- 4 vectors, from exact fractions: both sums, the numerator alone, and the denominator alone
  past the doubles. The denominator case has `abs: 0`, since `1e-308` is below the usual
  `abs: 1e-15`.
- A Python test and a C# test fail on the old code, as do 4 vectors in Python and 3 in C#. The
  fourth passed in C# only through its old `abs: 1e-15`. Mutants 8 of 8.
