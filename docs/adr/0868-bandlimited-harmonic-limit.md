# ADR 0868: band-limited oscillators sum at most 2^20 harmonics

Status: accepted, 2026-12-15.

## Context

`bandlimited_sawtooth`, `bandlimited_square` and `bandlimited_triangle` (ADRs 0307, 0309) sum
every harmonic `k` with `k·|f| < fs/2`, `K` of them, for each sample. Nothing bounded `K`: at
`fs = 1e308`, `f = 1` it is 5e307, so the call never finished in either language, and where
`fs/(2f)` overflowed Python raised `OverflowError` rather than `ValueError`.

## Decision

- `K` is at most 2^20. Where `(2^20 + 1)·|f| < fs/2` in floating point (the same test that
  defines `K`, so exactly when `K` would exceed 2^20), `frequency` is `invalid_argument`. The
  product may overflow to infinity, which is never below `fs/2`, so it is safe to form first.
- 2^20 puts the lowest frequency at `fs/2^21`, 0.09 Hz at 192 kHz, below any audio use, and keeps
  a call to about a million terms a sample (seconds in Python, milliseconds in C#). A budget on
  `K` times the sample count was rejected: whether a frequency is allowed should not depend on
  the length asked for.

## Consequences

- Every call finishes. Calls with `K ≤ 2^20` are unchanged bit for bit.
