# ADR 0805: Spectral variation divides the widths by a power of 2 too

Status: accepted, 2026-12-11. It amends [ADR 0690](0690-spectral-variation-scaled.md), from the
review of ADRs 0119 to 0140.

## Context

`variation = 1 − Σ d₀d₁w / sqrt(Σ d₀²w · Σ d₁²w)`. ADR 0690 divided each frame's densities by a
power of 2, so the densities are in [1, 2) at their largest, but left the widths `w` as given.
The product under the square root grows like the width squared:

- On `f = [0, 10²⁰⁰]` the product is past the doubles, the square root is infinite, and
  identical frames gave 1, not 0.
- On `f = [0, 10⁻²⁰⁰]` it underflows to 0: Python raised `ZeroDivisionError`, which is not the
  documented `ValueError`, and C# gave −∞.

## Decision

The widths are divided by `2^e`, `e` the exponent of the widest, exactly, before the frames'
power check and the sums. The variation is homogeneous of degree 0 in the widths, so wherever
nothing over- or underflowed before, every sum is the old one over `2^e` and the result is the
old one to the bit. Scaling comes before the power check in both languages, so they reject the
same records.

## Consequences

- Two vectors, worked by hand in exact fractions: the uneven case on bins `2^600` and `2^−600`
  Hz wide.
- Tests in both that scaling the frequency axis by `2^±600` or `2^±1000` leaves the variation
  unchanged to the bit.
- An axis whose widths are themselves past the doubles (edges near `±8·10³⁰⁷`) and bin powers
  that underflow before the densities are formed remain open leads, shared with the other step
  density measures.
