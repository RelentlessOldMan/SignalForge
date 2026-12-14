# ADR 0834: C# checks arguments in Python's order

Status: accepted, 2026-12-14. From the review of ADRs 0141 to 0160.

## Context

When a call has more than one bad argument, both languages raise a bad-argument error, so the
vectors (`invalid_argument`) agree. But the C# `ParamName` names whichever argument was checked
first, and in some places C# checked in a different order from Python:

- `OddEvenRatio`, `Tristimulus` and `HarmonicDeviation` checked each height and its order as a
  pair. So `heights = [1, NaN]`, `orders = [-1, 2]` named `orders`, where Python, checking every
  height before any order, names `heights`.
- `Autocorrelation` (both overloads) checked `maxLag` before the samples.
- `Mfcc` checked `nCoefficients` and `floor` before the filterbank's weights.
- `Idct` and `CepstralLifter` named `samples` for their `coefficients` argument, through the check
  they share with `Dct`.

## Decision

- C# now checks in Python's order. The three harmonic measures share `CheckHarmonics`: the
  lengths, then every height, then every order.
- The shared DCT check takes the caller's argument name.
- Python is unchanged.

## Consequences

- 7 C# tests pin the named argument. Vectors can't, since both orders are `invalid_argument`.
- A new measure with several checks should list them in the same order in both languages.
