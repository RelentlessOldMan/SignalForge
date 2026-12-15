# ADR 0872: a supersaw voice past the doubles is invalid_argument

Status: accepted, 2026-12-15.

## Context

`supersaw` (ADR 0316) tunes voice `k` to `f·2^(c_k/1200)`. At a huge `detune` the power is past
the doubles. C# `Math.Pow` gives infinity, and the voice's sawtooth then rejects it as
`invalid_argument`. Python's `2 ** x` raises `OverflowError` instead, which is not the contract.

## Decision

- An overflowing `2^(c_k/1200)` is taken as infinity in Python too, so the voice frequency is
  infinite (or NaN at `f = 0`) and rejected by the sawtooth, as in C#. The C# code is unchanged.
- The power stays `2 ** x` (C `pow`, as `Math.Pow`), so every finite voice is unchanged bit for
  bit.

## Consequences

- No finite arguments give `OverflowError`.
