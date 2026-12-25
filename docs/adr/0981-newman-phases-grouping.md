# ADR 0981: Newman phases are computed as π·(k·k)/K

Status: accepted, 2026-12-25.

## Context

`newman_phases` returns `π·k²/K`. C# computed `π·((double)k·k)/K`; Python `π·k·k/K`, which
rounds `π·k` first. The two differ by an ulp for most counts above 11 (at `K = 12`, `k = 11`:
`31.677725923697082` against `31.67772592369708`). The conventions gave no grouping, and the
vectors' tolerance of `1e-12` hid the difference. Found by a deep review of the waveforms module.

## Decision

The phase is `π·(k·k)/K`, `k·k` formed in double (exact below `2^26`), then times `π`, then
divided by `K`: two roundings after the exact square, against three. Python now groups it so.

## Consequences

- An exact vector (`tol` 0) at `K = 12`, from the stdlib with that grouping; mutants 2 of 2.
