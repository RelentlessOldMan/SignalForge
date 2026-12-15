# ADR 0871: the bandlimited impulse train needs fs/(2|f|) below 2^52

Status: accepted, 2026-12-15.

## Context

`blit` (ADR 0320) uses `M = 2H + 1`, with `H` about `fs/(2|f|)`. For a frequency tiny beside the
sample rate, `fs/(2|f|)` overflowed: C# gave NaN samples (`sin` of infinity) and Python raised
`OverflowError` from `floor` or from the integer `M`. Short of overflow, once `fs/(2|f|)` reaches
2^52, `2H + 1` is no longer an exact odd integer in a double, and `M·πv` keeps no digit of the
phase, so the samples mean nothing.

## Decision

- `fs/(2|f|) < 2^52` is required, else `invalid_argument` naming `frequency`, checked before any
  sample (so it holds for no samples too). Below it, `H ≤ 2^52 − 2` and `M ≤ 2^53 − 3`, exact.
- The closed form is unchanged; the limit follows the doubles, not a running time, unlike the
  summed oscillators' 2^20 (ADR 0868), since `blit` costs the same at any `H`.

## Consequences

- Every call with `fs/(2|f|) < 2^52` is unchanged bit for bit.
