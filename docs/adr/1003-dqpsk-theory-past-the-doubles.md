# ADR 1003: DQPSK theory past the doubles

Status: accepted, 2026-12-27. Python only; C# already gave these values.

## Context

`dqpsk_ber_theory` sums `exp(−γ(2 + √2·sin θ))/(√2 + sin θ)` over 4096 values of θ (ADR 0773).
From about 3077.25 dB, `γ = Eb/N0` is near `1.8·10³⁰⁷`, and `γ·(2 + √2·sin θ)` overflows to
`+inf` for the θ where `sin θ` is largest. The term is `exp(−inf) = 0`, which is right: every
term is at most `exp(−(2 − √2)γ)/(√2 − 1)`, far below the smallest double. C# gives 0 there.

NumPy, though, raises an overflow `RuntimeWarning` for the product. Under the test suite's
warnings-as-errors this failed, and a caller who turns warnings into errors got an exception
for a valid argument. A review of the metrics module found it; a sweep of every other theory
function from 2900 to 3100 dB found no other warning.

## Decision

The product and exponential run under `np.errstate(over="ignore")`. The result is unchanged:
0, as before, now without the warning.

## Consequences

- Three vectors at 3077.5, 3080 and 3082.5 dB, expected 0 exactly, from the bound above.
  Before the change all three failed with the warning.
- Mutants 3 of 3.
