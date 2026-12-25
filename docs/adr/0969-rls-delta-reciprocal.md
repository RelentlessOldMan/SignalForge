# ADR 0969: An RLS delta whose reciprocal is past the doubles is an argument error

Status: accepted, 2026-12-24.

## Context

The RLS equalizer and the RLS decision-feedback equalizer start their inverse correlation at
`I/δ`. They took any finite `δ > 0`, but below about `5.6·10⁻³⁰⁹` the reciprocal is +∞: with
`δ = 10⁻³²⁰` `rls_equalizer` returned NaN outputs in both languages, and `dfe_equalizer`
raised that the samples were too large, though they were not. Found by a deep review of the
synchronization module.

## Decision

`δ` must be finite and above 0 with `1/δ` finite; otherwise `invalid_argument`, naming `delta`.
This was taken over clamping `δ`, which would silently change the start the caller asked for.

## Consequences

- 2 vectors (`rls_equalizer.delta_reciprocal_past_the_doubles`,
  `dfe_equalizer.rls_delta_reciprocal_past_the_doubles`), and a test in each language that the
  error names `delta` and that `δ = 10⁻³⁰⁸` is taken.
