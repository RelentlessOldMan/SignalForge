# ADR 0853: Multitone's errors name the arrays

Status: accepted, 2026-12-14. Follows ADRs 0841 and 0847 to 0852.

## Context

From the ADR 0841 lead: C# `Multitone` and `RealMultitone` pass each frequency, amplitude and phase
to `Tone` and `RealTone`, whose checks named their own parameters. `frequencies: [10, NaN]` named
`frequency`, and a non-finite amplitude or phase named `amplitude` or `phase`, names the multitone
methods do not have.

## Decision

`CheckMultitone`, shared by both, now checks every frequency, amplitude and phase for finiteness
after the length checks, and names `frequencies`, `amplitudes` and `phases`. The tones' own checks
stay and are no longer reached from here.

Python raises `ValueError` without a name, so it is unchanged.

## Consequences

- `WaveformTests.MultitoneErrorsNameTheArrays` fails on the old code; it has a bad first element
  as well as a bad last one, so the loop's bounds are both covered.
- Mutants 5 of 5.
