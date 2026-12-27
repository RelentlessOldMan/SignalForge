# ADR 1001: Units check their arguments in turn

Status: accepted, 2026-12-27. It applies ADRs 0834 and 0990 to the units module.

## Context

ADR 0834 says both languages check arguments in the same order. ADR 0990 says each scalar is
checked in full before the next. A deep review of the units module found three places where
neither held:

- C# `ErbSpace` and `OctaveBands` tested both frequencies in one condition and always named
  `maxFrequency`, even when `minFrequency` was the bad one.
- Python checked both with one message naming both. It also read `max_frequency` (and refused
  a NaN there) before checking the sign of `min_frequency`. So `octave_bands(3, 0, nan)` named
  max, while C# would name min once it named the right argument.
- C# `HzToMel` and `MelToHz` checked the value before the scale. Python checks the scale first.

## Decision

`erb_space` and `octave_bands` check `min_frequency` in full (finite, then at least 0 or above
0), and then `max_frequency` in full (finite, then above `min` or at least `min`). Each error
names its own argument: in C# as an `ArgumentOutOfRangeException` with that `ParamName`, and
in Python as a message that starts with the name. C# `HzToMel` and `MelToHz` check the scale
before the value, as Python does. Every argument that passed before still passes, and every
one that failed still fails.

## Consequences

- A check-order test in each language with ten calls that each have two bad arguments.
- Mutants 10 of 10.
