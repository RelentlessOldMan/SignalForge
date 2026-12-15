# ADR 0855: LPC errors name the caller's parameters

Status: accepted, 2026-12-14. Follows ADRs 0841 and 0847 to 0854.

## Context

From the ADR 0841 lead, in C#:

- `ItakuraSaito` and `CepstralDistance` check that each model filter is minimum phase through
  `LpcToReflection`, which named `coefficients`: `test: [1, 2]` named `coefficients`.
- `ItakuraSaito` builds the reference's autocorrelation through `LpcToAutocorrelation`, which
  named `coefficients` for an unstable reference.
- `LpcToAutocorrelation([1, 0.9], 1e308, 1)` named `power`: the zero-lag value
  `error / prod(1 − |k|²)` passes the doubles and `ReflectionToAutocorrelation` rejected it under its
  own name. Through `ItakuraSaito` the same named `power` for `referenceError`.

## Decision

`LpcToReflection` and `LpcToAutocorrelation` gain private overloads that take the caller's names;
the public ones pass their own. `LpcToAutocorrelation` checks the zero-lag value itself and names
the error. `ItakuraSaito` passes `test`, `reference` and `referenceError`, and `CepstralDistance`
passes `reference` and `test`.

Python raises `ValueError` here too, without a name. Its message for the power past the doubles
says `power must be a finite number`, from the same callee; messages are not compared between the
languages, so it is unchanged.

## Consequences

- A test each in `ItakuraSaitoTests`, `CepstralDistanceTests` and `LpcToAutocorrelationTests` fails
  on the old code.
- Mutants 11 of 11. The private overloads' other checks (empty, non-finite, first coefficient,
  order) are reached only through the public methods, whose names they keep, as every caller checks
  the filter first.
