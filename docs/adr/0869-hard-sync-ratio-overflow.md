# ADR 0869: hard-synced sawtooth rejects a frequency ratio past the doubles

Status: accepted, 2026-12-15.

## Context

`hard_sync_sawtooth` (ADR 0315) scales the master's phase `m` by `frequency / sync_frequency`.
Both may be finite while the ratio overflows (`frequency = 1e308`, `sync_frequency = 0.3`): the
samples were then infinity times `m`, NaN at `m = 0` and `inf − inf` elsewhere.

## Decision

- An infinite ratio is `invalid_argument`, naming `frequency` ("frequency/sync_frequency is past
  the doubles"), checked once before any sample.
- A huge but finite ratio is still accepted: its samples are finite, though at that size the
  slave's fraction carries no information, as for every oscillator at a frequency far past the
  sample rate.

## Consequences

- No finite arguments give NaN samples. Every other call is unchanged bit for bit.
