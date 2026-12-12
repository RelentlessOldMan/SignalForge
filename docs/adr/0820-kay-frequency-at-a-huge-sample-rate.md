# ADR 0820: Kay frequency at a huge sample rate

Status: accepted, 2026-12-11. It amends ADR 0123, from the review of ADRs 0119 to 0140.

## Context

`kay_frequency` returned `fs·Σ w_n Δ_n / (2π)`, multiplying by the sample rate first. The
weighted step is at most π in magnitude, so the frequency is at most `fs/2`, but the product
passes the doubles for `fs` above about `5.7·10³⁰⁷`: a tone at a quarter of `1.5·2^1023` Hz gave
`inf`, in both languages.

## Decision

`fs = m·2^e` with `m` in `[1, 2)` (or `[½, 1)` in Python's `frexp`, the same bits); the result is
`(m·Σ w_n Δ_n / (2π))·2^e`. Scaling by a power of 2 is exact, so the result is the old one to the
bit wherever that was finite and not subnormal.

## Consequences

- One vector by hand: quarter steps at `fs = 1.5·2^1023`, frequency `1.5·2^1021`.
- Tests in both: sample rates up to the largest double give the frequency at the mantissa scaled
  by `2^e`, exactly.
