# ADR 0847: Errors through the filter and the envelope follower name the caller

Status: accepted, 2026-12-14. Follows ADR 0841.

## Context

The lead from ADR 0841: a public C# method that calls another public method passes the callee's
parameter names through. Confirmed with failing tests:

| Public methods | Case | Old `ParamName` | Now |
|---|---|---|---|
| `Svf` (real and complex) | empty samples | `length` | `samples` |
| `DeEsser` | empty samples | `length` | `samples` |
| `Duck` (real and complex) | key empty or not finite | `samples` | `key` |
| `Vocoder` | carrier or modulator empty | `length` | `carrier` |
| `Vocoder` | carrier or modulator not finite | `samples` | `carrier`, `modulator` |
| `Vocoder` | a modulator band past the doubles (`double.MaxValue` samples) | `samples` | `modulator` |

`Svf`'s own empty check, in its shared coefficients, named that helper's parameter `length`,
which ADR 0841's scan missed.

## Decision

As in ADR 0841: `Svf` and `EnvelopeFollower` gain private overloads that take the caller's
name for the samples, and the public ones pass `nameof(samples)`. `Duck` gains a private
overload with the key's name. `DeEsser` makes its key from its samples, so its key errors name
`samples`, as a key filtered past the doubles did before.

Python raises `ValueError` without a name, so it is unchanged. The messages now say which
argument is empty or not finite.

## Consequences

- C# tests in `SvfTests`, `DuckTests`, `DeEsserTests` and `VocoderTests`; all but the `DeEsser`
  key case fail on the old code. That case passed before and guards the name `DeEsser` passes.
- Mutants 11 of 11. Four first died on analyzer errors (CA1507, CA2208) at compile time, and were
  re-run with another parameter's `nameof` so the tests killed them.
- The rest of the lead stays in `docs/status.md`.
