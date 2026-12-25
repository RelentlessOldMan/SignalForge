# ADR 0970: The timing offset's zero is +0.0

Status: accepted, 2026-12-24.

## Context

`timing_offset` computes `τ = −sps·arg(S)/(2π)`. Where `arg(S)` is 0 (a zero sum, or a real
positive one) that is `−0.0`, which is not negative, so it was returned as is in both
languages: `[1, 0, 1, 0]` at `sps = 2` gave `−0.0`. The result is documented in `[0, sps)`,
and a caller that tests the sign, or prints the value, saw a negative zero. Found by a deep
review of the synchronization module, with two XML doc errors in C#: `TimingRecovery.Errors`
said the first error is always 0, which early-late's is not, and `Equalization.Errors` said
"reference minus output", which the constant-modulus and multimodulus equalizers' blind error
is not.

## Decision

A zero result is `+0.0` in both languages. The two XML docs now say what the fields hold.

## Consequences

- A test in each language on a zero and a real positive sum. Vectors compare zeros without
  their sign, so none was added.
