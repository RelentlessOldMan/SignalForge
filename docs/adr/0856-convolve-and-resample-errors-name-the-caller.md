# ADR 0856: Convolution, pulse shaping and the fixed-ratio resamplers name the caller's parameters

Status: accepted, 2026-12-14. Follows ADRs 0841 and 0847 to 0855.

## Context

From the ADR 0841 lead, in C#:

- `Convolve` with an empty `x` or `h`, and `Upsample` with an empty `x`, threw `ArgumentException`
  with no `ParamName`.
- `PulseShape(symbols, taps, 0)` named `factor`, from `Upsample`; an empty `symbols` or `taps` named
  nothing, from `Upsample` and `Convolve`.
- `Interpolate(x, 0)` named `up` and `Decimate(x, 0)` named `down`, from `Resample`.

## Decision

The shared checks take the caller's names. `Convolve` names `x` and `h`, `Upsample` names `x` and
`factor`, `PulseShape` checks its own arguments first and names `symbols`, `taps` and
`samplesPerSymbol`, and `Interpolate` and `Decimate` reach `Resample` through a private overload
that names `factor`. `Resample` and `ResampleTaps` still name `up` and `down`.

Python raises `ValueError` in each case. Its message for `interpolate(x, 0)` and `decimate(x, 0)`
says `up and down must be at least 1`; messages are not compared between the languages, so it is
unchanged.

## Consequences

- `ConvolveNameTests` fails on the old code in all four of its tests.
- Mutants 21 of 21.
