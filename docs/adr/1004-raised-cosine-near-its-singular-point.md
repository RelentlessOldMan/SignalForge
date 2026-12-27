# ADR 1004: The raised cosine near its singular point

Status: accepted, 2026-12-27.

## Context

With multipath, the link's theory is the matched-filter bound. It needs the raised cosine
`ρ(t) = sinc(t)·cos(πβt)/(1 − (2βt)²)` at each path spacing `t` in symbols. At `2β|t| = 1`
this is 0/0, and both languages tested `|t| == 1/(2β)` to take the limit `(π/4)·sinc(t)`
there.

A deep review of the link module found the test misses when `1/(2β)` rounds but `2βt` does
not. At `rolloff = 0.6666666666666667`, 4 samples a symbol and paths 3 samples apart,
`1/(2β)` is 0.7499999999999999 while `1 − (2β·0.75)²` is exactly 0. Python raised
`ZeroDivisionError`, and C# divided by zero and gave a theory of ½. Near the point, but not
at it, both forms lose digits: `cos(πβt)` is a small difference of rounded values, about
`5·10⁻⁹` relative at `e = 10⁻⁸`.

## Decision

With `e = 1 − 2β|t|`, `cos(πβt) = sin(πe/2)` and `1 − (2βt)² = e·(2 − e)`. Where `|e| < 1/8`,
`ρ(t) = sinc(t)·sin(πe/2)/(e·(2 − e))`, with `(π/4)·sinc(t)` at `e = 0`. This is the same
function, with no cancellation. The old form is kept elsewhere, so `ρ` is unchanged away
from the point.

## Consequences

- Two tests in each language: the case above, expected `(1/2)·erfc(√E_h)` at 0 dB with
  `ρ = √2/6`, and one at `rolloff = 0.65`, where `e = 0.025`. Before the change the first
  failed in both languages. They are tests, not vectors: the bound needs noise, and the
  cross-language compare checks every field of a vector's report, which noise makes differ.
- Mutants 10 of 10.
