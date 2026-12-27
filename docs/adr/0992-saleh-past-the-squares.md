# ADR 0992: Saleh past the squares

Status: accepted, 2026-12-26.

## Context

`saleh_amplifier` computed `r² = |x|²` and then `x·αa/(1 + βa·r²)·e^{jΦ}` with
`Φ = αφ·r²/(1 + βφ·r²)`. Past `r ≈ 1.3e154` the square overflows, `Φ` becomes `inf/inf`, and the
output is NaN where it is small and finite: `r = 1e155` with `(2, 1, 1, 1)` gave NaN for about
`2e-155·e^{j}`. A product `β·r²` past the doubles with `r²` itself finite gave 0 for the phase in
place of `αφ/βφ`, and `βa = 0` gave NaN from `0·inf`. A deep review of the channel module found
it in both languages.

## Decision

- The products are taken as `(β·r)·r`, so a square past the doubles overflows only where the
  product does: a tiny `β` with a large `r` keeps its exact value. `βa = 0` gives the gain `αa`
  without computing a product.
- Where `1 + βa·r²` is not finite, the gain is computed from
  `A(r) = αa/(βa·r)`, as `(αa/βa)/h·½`, or `(αa/h)/βa·½` when `αa/βa` overflows, on the unit
  phasor `(x/2)/h`, with `h = |x/2|` (finite where `|x|` need not be). The `1` it drops is below
  one part in `1e308`.
- Where `αφ·r²` or `1 + βφ·r²` is not finite, `Φ = αφ/(r⁻² + βφ)` with `r⁻¹ = ½/h`; `αφ = 0`
  keeps `Φ = αφ`. `r⁻²` can underflow there only where `Φ` is past about 1e16 radians, which no
  double phase resolves.
- A non-finite sample still comes out NaN: its unit phasor or its phase is NaN.

## Consequences

- Both languages change the same way. Eight vectors with exact-rational or hand values
  pin `r²` past the doubles, the products past the doubles, the linear model, `|x|` past the
  doubles, the identity there, tiny betas, `αa/βa` past the doubles, and an infinite sample.
  Mutants 14 of 14. Results below the overflow can move by an ulp from the
  changed order of the products; no vector moved.
