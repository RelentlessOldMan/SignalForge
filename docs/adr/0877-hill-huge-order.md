# ADR 0877: the Hill number and Rényi diversity split q ln m at a huge order

Status: accepted, 2026-12-15.

## Context

Above `q = 3/2` the Hill number (ADR 0563) and the Rényi diversity (ADR 0566) form
`(q ln m + ln Σ (pᵢ/m)^q)/(1 − q)`, `m` the largest share. Any finite `order ≥ 0` is allowed, but
at an order near the largest double, `q ln m` overflows to `−∞` whenever `ln m` is below about
`−1.8e308/q`, and the result came back `+∞`. The true value tends to `1/m` (`−ln m` for Rényi):
16 equal shares give 16 at every order. Hill evenness, Rényi evenness and the Sharma–Mittal
diversity are built on these two, so they gave `∞` or NaN too. Found by fuzzing the functions that
take a record with extreme finite values.

## Decision

- When `q ln m` is infinite, form `ln m·(q/(1 − q)) + ln Σ (pᵢ/m)^q/(1 − q)` instead. `q/(1 − q)`
  is finite (about −1) at any `q` in this branch, and `ln Σ` lies between 0 and `ln K`.
- Every order where `q ln m` is finite keeps the old form, so those results are unchanged bit for
  bit.

## Consequences

- At an order near the largest double the Hill number is `1/m` to the last digit, as the limit
  gives.
