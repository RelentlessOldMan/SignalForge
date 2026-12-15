# ADR 0850: TwoBandCompress's errors name the band

Status: accepted, 2026-12-14. Follows ADRs 0841 and 0847 to 0849.

## Context

From the ADR 0841 lead: C# `TwoBandCompress` passes each band's threshold and ratio to `Compress`,
whose shared check named its own parameters. `lowRatio: 0.5` named `ratio`, and a NaN
`highThresholdDb` named `thresholdDb`, which leaves the caller unable to tell which band is wrong.

## Decision

The real `Compress` gains a private overload that takes the caller's names for the threshold and
ratio, as does `CheckCompress`; the public method and the other callers pass their own names.
`TwoBandCompress` passes `lowThresholdDb`, `lowRatio`, `highThresholdDb` and `highRatio`. The
messages now use the C# name (`thresholdDb must be finite` where it said `threshold_db`).

Python raises `ValueError` without a name, so it is unchanged.

## Consequences

- `TwoBandCompressTests.ErrorsNameTheBand` fails on the old code.
- Mutants 8 of 8.
