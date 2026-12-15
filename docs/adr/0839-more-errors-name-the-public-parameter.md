# ADR 0839: More errors name the public parameter

Status: accepted, 2026-12-14. Follows ADR 0838.

## Context

After ADR 0838, a scan of the C# library for `nameof` in private helpers found more errors
whose `ParamName` is a parameter the public method does not have:

| Public methods | Old `ParamName` | Now |
|---|---|---|
| `Crossfade` (real and complex) | `lengthA`, `lengthB` | `a`, `b` |
| `EncodeSamples` (real and complex) | `parts` | `x` |
| `QpskLink`: FSK, OFDM and multipath checks | `c` | `config`, as its other checks |
| `PhaseNoiseSsb`, `IntegratedPhaseNoise`, `PhaseNoiseSpurs` and their complex forms | `d` | `samples` |
| `ToneMetrics`, `Sfdr`, `TwoToneImd`, `TwoToneIp2`, `TwoToneIp5` | `d` | `samples` |
| `DwtMultilevel`, `Swt`, `Wpt`, `Dwt2Multilevel`, `Swt2` | `values` | `samples` |
| `IdwtMultilevel`, `Iswt`, `Iwpt` | `values` | `coefficients` |
| `Idwt2Multilevel`, `Iswt2` | `values` | `approximation` |

The 2D inverses rebuild each level from the approximation and that level's details. The
approximation is the chain the error is about, so it is the name given.

## Decision

As in ADR 0838: each helper takes the caller's parameter name. `ToneGroups` is a constructor,
which the first scan missed.

Python raises `ValueError` without a name, so it is unchanged.

## Consequences

- 8 C# tests check `ParamName`. 7 fail on the old code; the `ToneMetrics` one was added after
  the fix, and its mutants are killed. The Iswt and Iswt2 inputs were found by a search in Python
  (same algorithm) so that the first of two levels overflows. Mutants 21 of 21.
- A wider scan lists about 30 more `nameof` sites, in `Spectral.cs`, `SignalFiles.cs`,
  `Sync.cs` and `Dsp.cs`, whose names it cannot match to a public parameter. Most are parameters
  with tuple types or defaults, which the scan cannot parse. They are a lead in `docs/status.md`.
