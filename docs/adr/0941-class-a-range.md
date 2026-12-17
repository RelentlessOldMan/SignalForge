# ADR 0941: Class A noise at the ends of the doubles

Status: accepted, 2026-12-17.

## Context

ADR 0934's variance `sₘ = P·(m/A + G)/(1 + G)` was computed left to right, so `P·(m/A + G)`
overflowed for `P` near the largest double although `sₘ` itself is finite: at `P = 1e308`,
`A = 1`, `G = 10`, `class_a_noise` returned inf and `class_a_pdf` 0. At the other end a
subnormal `s₀` (`G = 1e-320`) made `w₀/(π·s₀)` infinite, and `inf·0` turned a density of about
0.1 into NaN; a variance that underflowed to 0 raised `ZeroDivisionError` in Python.

## Decision

- `sₘ = P·((m/A + G)/(1 + G))`, the ratio first. The ratio is at most `max(1, M/A)`, so the
  product overflows only where `sₘ` really is past the doubles.
- A variance that is not a positive finite double raises `ValueError` / `ArgumentException`
  ("a Class A variance is past the doubles") in `class_a_pdf` and `class_a_noise` alike: one
  rule for the terms, though the noise could be drawn with a variance of 0.
- In the density, a term whose factor `wₘ/(π·sₘ)` overflows is computed in logs,
  `e^(ln(wₘ/π) − ln sₘ − r²/sₘ)`; that is 0 wherever `e^(−r²/sₘ)` underflows, and finite and
  accurate where the term is. A density that is still past the doubles raises.
- The shared vectors add `P = 2^1012` (checked exactly against `P = 1` scaled), subnormal
  variances (checked by hand, and in decimal arithmetic for the peak), and the three errors.

## Consequences

- Results inside the old range change in the last bit at most (the product's rounding order).
- A caller who wants the density where it overflows (at `z = 0` with a subnormal `s₀`) gets an
  error instead of inf, as every other overflow in the library does.
