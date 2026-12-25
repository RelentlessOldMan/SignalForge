# ADR 0968: Least-squares taps past the doubles without a warning

Status: accepted, 2026-12-24.

## Context

`dfe_least_squares` solves on records scaled by powers of two (ADR 0635) and scales the
forward taps back by `2^(e_t − e_x)`. Where a tap is past the doubles, C# gave ±∞, but Python's
`np.ldexp` emitted `RuntimeWarning: overflow`, an error under the warnings filter the tests
use: one sample `1e-300` with training `1e300` (tap `1e600`). Found by a deep review of the
synchronization module.

## Decision

The scale back ignores overflow in Python, as the CFAR thresholds do (ADR 0964): a part past
the doubles is ±∞, the other part keeps its value, in both languages.

## Consequences

- 3 vectors in `dfe_least_squares.json`, by hand from `w = t/x`: `+∞`, `−∞`, and `+∞ + 10³⁰⁰j`.
