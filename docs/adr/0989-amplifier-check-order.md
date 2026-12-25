# ADR 0989: Amplifier check order

Status: accepted, 2026-12-25.

## Context

ADR 0834 has both languages check arguments in the same order. Python's `saleh_amplifier`,
`rapp_amplifier` and `ghorbani_amplifier` checked every parameter for finiteness first, then the
ranges, and named two parameters in one message ("beta_a and beta_phi must not be negative").
C# checked each parameter in full, but Saleh took `alphaPhi` before `betaA`, and Ghorbani took
`x1, x2, y2, x4, y1, y4, x3, y3`. So `ghorbani_amplifier` with a negative `x3` and a NaN `x4`
named `x4` in both languages, but for different reasons, and Saleh with a negative `beta_a` and a
NaN `alpha_phi` named `alphaPhi` in C# and `alpha_phi` in Python only by chance. Found by a deep
review of the channel module.

## Decision

Each amplifier checks its parameters in the order of the parameters, each in full (finite and
in range) before the next, in both languages. Each Python message names one parameter.
`modified_rapp_amplifier` already did this.

## Consequences

- Both languages change: Python for Saleh, Rapp and Ghorbani, C# for Saleh and Ghorbani. Tests
  in both languages pin the order with two bad parameters. The vectors are unchanged: each has
  one bad parameter. Mutants 10 of 10.
