# ADR 0947: a cap on the Doppler sinusoids

Status: accepted, 2026-12-17.

## Context

`doppler_fading`, `rician_doppler_fading` and `doppler_multipath` (ADRs 0931 to 0933) took any
`num_sinusoids` of at least 1 and drew that many phases and angles before looking at the
samples, so a slip such as `10**9` allocated 8 GB even for no samples (in C#, up to `int.MaxValue`).
A Clarke sum-of-sinusoids model takes 8 to 64, and every sample costs `M` operations.

## Decision

- `num_sinusoids` is from 1 to `2^20` (`MAX_SINUSOIDS` in `channel`, `Channel.MaxSinusoids`),
  checked by one helper in each language before anything is drawn or allocated
  (`doppler_multipath` checks it itself before its row of ones, then again in `doppler_fading`,
  path by path). The shared vectors `rician_doppler` and `doppler` hold the cap for all three. Past the cap is
  `invalid_argument`. `2^20` is far above any use and still only 16 MB of phases and angles.

## Consequences

- Inputs within the cap give the same results as before.
