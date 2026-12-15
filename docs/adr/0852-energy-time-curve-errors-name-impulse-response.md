# ADR 0852: EnergyTimeCurve's errors name the impulse response

Status: accepted, 2026-12-14. Follows ADRs 0841 and 0847 to 0851.

## Context

From the ADR 0841 lead: C# `Measurements.EnergyTimeCurve(impulseResponse)` passes its input to
`Spectral.AnalyticSignal`, whose checks named its own parameter. `EnergyTimeCurve([])` and an
impulse response with a NaN named `samples`, a name `EnergyTimeCurve` does not have.

## Decision

`AnalyticSignal` gains an internal overload that takes the caller's name; the public one passes
`nameof(samples)`, and `EnergyTimeCurve` passes `nameof(impulseResponse)`. The other callers
(`InstantaneousFrequency`, `FrequencyShift`, `SsbModulate`) already call their input `samples` or
check it themselves first, so they are unchanged.

Python raises `ValueError` without a name, so it is unchanged.

## Consequences

- `EnergyTimeCurveTests.ErrorsNameImpulseResponse` fails on the old code.
- Mutants 4 of 4.
