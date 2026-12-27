# ADR 0995: Rayleigh BER past the doubles

Status: accepted, 2026-12-26.

## Context

`qpsk_ber_rayleigh_theory` computed `Pb = 1/(2·(1+γ)·(1 + √(γ/(1+γ))))`. From about 3077 dB
(γ ≈ 4.5e307) that product overflows and `Pb` came out 0, where it is a subnormal near
`1/(4γ)`; above about 3080 dB `γ` itself overflows and the code returned 0, though `1/(4γ)`
stays above the smallest double up to about 3233 dB. Both languages. A deep review of the
metrics module found it.

## Decision

- `Pb = (½/(1+γ)) / (1 + √(γ/(1+γ)))`, divided in turn, so nothing overflows while `γ` is finite.
- Where `γ` overflows, `Pb = ¼·10^(−dB/10)`: the high-`γ` limit, whose relative error `3/(4γ)` is
  below a part in 1e300 there. `+∞` dB still gives 0.

## Consequences

- Both languages change. Six vectors from 60-digit decimals in the `error_rates` generator, from
  3077 to 3240 dB, with an absolute tolerance of 1e-323 for a subnormal's last bits; five fail on
  the old code. Mutants 4 of 4.
- The other theory functions still give 0 above about 3080 dB; there their true values are far
  below the smallest double, so that is exact.
