# ADR 0997: Pawula's tail past the doubles

Status: accepted, 2026-12-26.

## Context

A deep review of the metrics module found that, from about 3005 dB to 3077 dB, Python's
`psk8_ber_theory`, `psk8_ser_theory`, `psk16_ber_theory` and `psk16_ser_theory` raised
NumPy's overflow `RuntimeWarning`. There, `k / sin²θ` in Pawula's integrand passes the largest
double near θ = 0. The value, 0, was right (the true rate is below `exp(−Es/N0 sin²(π/M))`, far
below 5e-324), and C# gave the same 0 silently. But under warnings as errors, which is how the
test suite runs, the call failed. Above 3077 dB, `k` itself is infinite and returns 0 early.

## Decision

Python computes that term with NumPy's overflow warning off, as C# does: an infinite exponent
gives the term `exp(−inf) = 0`. No value changes.

## Consequences

- Twelve vectors at 3005 to 3077 dB, expected 0 by the bound above, in `error_rates.py` and
  `psk16_theory.py`. They failed under pytest before the fix, since the warning was an error.
- Other NumPy overflows in the theory functions are not yet checked the same way.
