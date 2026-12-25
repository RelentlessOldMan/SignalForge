# ADR 0980: Complex tones are formed part by part

Status: accepted, 2026-12-25.

## Context

C# forms a complex `tone` or `chirp` sample as `new Complex(A·cos θ, A·sin θ)`. Python computed
`A * np.exp(1j * θ)`: `1j * θ` and the product by `A` are complex products, whose imaginary part
`A·sin θ + 0·cos θ` adds `+0`, so where `A·sin θ` is `−0` (a negative amplitude at `θ = 0`)
Python gave `+0` and C# `−0`. `multitone` sums these tones and inherited the difference. The
values are equal, but the sign of zero shows in `atan2`, `copysign` and anything that divides by
the sample. Found by a deep review of the waveforms module.

## Decision

Python forms the sample's real and imaginary parts separately, `A·cos θ` and `A·sin θ`, as C#
does; `multitone`'s rescaled sums (ADR 0977) are put together the same way.

## Consequences

- Python only. The conformance runners compare values, not signs of zero, so there are no
  vectors; a Python test checks the imaginary `−0` of `tone`, `chirp` and `multitone` with
  negative amplitudes at 0 Hz. Mutants 3 of 3.
- A phase of `−0` still gives `+0`, in both languages: `2π·ν·0 + (−0)` is `+0`.
