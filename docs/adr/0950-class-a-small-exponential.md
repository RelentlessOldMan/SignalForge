# ADR 0950: Class A density terms whose exponential is under the normal doubles

Status: accepted, 2026-12-17.

## Context

`class_a_pdf` sums `(wₘ/(π·sₘ))·e^(−r²/sₘ)` and, since ADR 0941, takes a term in logs only where the
factor `wₘ/(π·sₘ)` overflows. Where the factor is finite but large and `e^(−r²/sₘ)` is subnormal,
the exponential keeps only a few bits and so does the product, though the product itself is a normal
double: at `P = 1`, `A = 1e-30`, `G = 1e-300` and `r²/s₀ = 740` the density, `1.3333e-22`, came out
`2.6e-3` too large. Found by the review of ADRs 0941 to 0947.

## Decision

- A term is `e^(ln(wₘ/π) − ln sₘ − r²/sₘ)` where the factor overflows or `e^(−r²/sₘ)` is below the
  smallest normal double, `2^−1022`; otherwise `(wₘ/(π·sₘ))·e^(−r²/sₘ)` as before. The log form's
  error grows with the size of its exponent, about `|exponent|·2^−53`, a few `1e-14` relative here,
  which is the conditioning of `e^(−r²/sₘ)` in the rounded `r²/sₘ` anyway.
- The generator works such terms in 40-digit decimal arithmetic, as it already did for an
  overflowing factor.

## Consequences

- No existing vector changes: none had a term with a subnormal exponential that mattered to the sum.
