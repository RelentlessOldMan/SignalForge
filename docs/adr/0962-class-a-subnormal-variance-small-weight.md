# ADR 0962: Class A density at a subnormal variance with a small weight

Status: accepted, 2026-12-21.

## Context

ADR 0950 took a term of `class_a_pdf` in logs where `wₘ/(π·sₘ)` overflows, taking that as the
sign of a subnormal `sₘ`. That holds only while `wₘ` is not small. At `P ≥ 1/2` (so ADR 0953's
rescaling does not run) with a large impulsive index, `w₀ = e^−A` is small enough that
`w₀/(π·s₀)` is finite while `s₀` is subnormal, and `π·s₀`, rounded in the subnormals, keeps only
a few bits. A review of ADRs 0952 to 0954 found errors up to `4·10⁻⁴` this way: at `P = 1`,
`A = 50`, `G = 10⁻³²⁰`, `z = 0`, `6.13907·10²⁹⁷` against `6.13947·10²⁹⁷` (both languages, bit
for bit). The vector generator had the same test and agreed with the library.

## Decision

- A term whose `sₘ` is under the normal doubles is taken in logs,
  `e^(ln(wₘ/π) − ln sₘ − r²/sₘ)`, whatever `wₘ/(π·sₘ)` is. `ln sₘ` of the subnormal double is
  accurate, so the term keeps the error of the exponential's argument, about `10⁻¹³` relative,
  as ADR 0950's terms do.
- The generator takes such a term in 40-digit decimals.

## Consequences

- Vectors `subnormal_variance_small_weight` (`P = 1`) and `..._under_one` (`P = 0.75`), both at
  `A = 50`, `G = 10⁻³²⁰`, fail on the old code.
- Every other vector is unchanged: where `sₘ` was subnormal and the factor finite before, no
  vector had one.
