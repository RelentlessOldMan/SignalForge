# ADR 0849: Rotary's errors name its own parameters

Status: accepted, 2026-12-14. Follows ADRs 0841, 0847 and 0848.

## Context

From the ADR 0841 lead: C# `Rotary` passes its horn and drum rates and its tremolo depth to
`Vibrato` and `Tremolo`, which named their own parameters. A NaN or phase-overflowing `hornRate` or
`drumRate` named `rate`, and a `tremoloDepth` outside [0, 1] named `depth`. That is worse than no
name, as `Rotary` has a `depth` of its own (the vibrato's swing).

## Decision

`Vibrato` (real) and `Tremolo` (real) gain private overloads that take the caller's names, and
`TremoloGain` takes them too; the public methods pass their own names. `Rotary` passes `hornRate`,
`drumRate` and `tremoloDepth`.

Python raises `ValueError` without a name, so it is unchanged.

## Consequences

- `RotaryTests.ErrorsNameRotaryParameters` fails on the old code.
- Mutants 7 of 9. The two survivors are equivalent: the horn tremolo's rate is the one `Vibrato`
  has already checked, and the drum tremolo's depth the one the horn tremolo has already checked.
  The names are kept so the calls read right.
