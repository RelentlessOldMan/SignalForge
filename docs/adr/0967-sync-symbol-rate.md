# ADR 0967: Frequency offset at any symbol rate, and the rate checked as a real number

Status: accepted, 2026-12-24.

## Context

`qpsk_frequency_offset` computed `arg(S)·Rs / (8π)`. The offset is at most `Rs/8`, but
`arg(S)·Rs` passes the doubles once `Rs` is above about `5.7·10³⁰⁷`, and both languages returned
+∞: QPSK symbols `e^{j(π/4 + 0.7k)}` at `Rs = 10³⁰⁸` gave +∞ for `1.114·10³⁰⁷`. Python checked
`symbol_rate` only with `0 < symbol_rate < inf`, in `qpsk_frequency_offset` and
`power_frequency_offset`: a string, `None` or `1j` raised `TypeError`, `10**400`
`OverflowError`, `True` was taken as 1, and a `numpy.float32` rate made the result a float32
(111.408455 for 111.40846016432674). Found by a deep review of the synchronization module.

## Decision

- Where `arg(S)·Rs` is infinite, the offset is computed as `arg(S)·(Rs/8)/π`. Elsewhere the
  formula is unchanged, so every finite result keeps its bits.
- Python takes `symbol_rate` through `real()` (any real number but a bool, as a float), then
  requires it positive; anything else is `invalid_argument`, as in C#.

## Consequences

- 4 vectors in `vectors/cases/sync_rate.json`, expected from `2.8·Rs/(8π)` with π to 40 digits
  (generator `vectors/generators/sync_rate.py`); the two `power_frequency_offset` cases passed
  before and guard the same range.
- Python tests for the rejected rates and for a float32 rate.
