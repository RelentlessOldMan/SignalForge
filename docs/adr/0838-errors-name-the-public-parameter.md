# ADR 0838: Errors name the public parameter

Status: accepted, 2026-12-14. From the review of ADRs 0171 to 0180.

## Context

Some C# measurements check their input inside a private helper that takes the powers as `p`.
The helper's errors used `nameof(p)`, so `ParamName` was `"p"`, a parameter the public method
does not have:

- `Clarity`, `Definition` and `CentreTime` on an all-zero response;
- `ModulationTransfer` on an all-zero response;
- `NoiseCompensatedDecay` with no energy above the noise;
- `PowerCcdf` and `PowerCcdfLevel` on empty or all-zero samples.

`StageSupport`'s "energy in the direct sound" error had no `ParamName` at all.

## Decision

Each of these helpers takes the caller's parameter name as `name`, as `CheckDctInput` does
(ADR 0834). The public methods pass `nameof(impulseResponse)` or `nameof(samples)`. A literal
would fail analyzer CA2208, which wants the helper's own parameters.

Python raises `ValueError` without a name, so it is unchanged.

## Consequences

- 6 C# tests check `ParamName`. All 6 fail on the old code. Mutants 7 of 7.
