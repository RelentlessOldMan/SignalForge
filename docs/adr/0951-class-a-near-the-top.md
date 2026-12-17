# ADR 0951: the Class A density near the top of the doubles

Status: accepted, 2026-12-17.

## Context

`class_a_pdf` computed `r² = re² + im²` and the factor `wₘ/(π·sₘ)` directly. With `P` near the
largest double both overflow though the density does not: at `P = 1e308`, `A = 1`, `G = 1e10` and
`z = 1.4e154`, `r²` is `1.96e308` and `π·sₘ` is past the doubles for every term, so the density came
out 0 where it is `4.4837e-310` (and NumPy warned of the overflow). Found by the review of ADRs 0941
to 0947; the factor's overflow turned up while fixing the first.

## Decision

- Where `r²` overflows, the value's parts are scaled by `2^−k`, `k = e − 500` for `e` the larger
  part's exponent (`2^e ≤ |part| < 2^(e+1)`; `frexp`'s exponent less 501 in Python, `ILogB` less
  500 in C#), so each scaled part is under `2^501` and the square under `2^1003`; then
  `r²/sₘ = (r'²/sₘ)·2^2k`. Where `r²` is finite, `k = 0` and nothing changes.
- Where `π·sₘ` overflows, the factor is `(wₘ/π)/sₘ`; elsewhere `wₘ/(π·sₘ)` as before.
- The generator takes such an `r²` in 40-digit decimals and its terms in its decimal branch.

## Consequences

- No existing vector changes.
