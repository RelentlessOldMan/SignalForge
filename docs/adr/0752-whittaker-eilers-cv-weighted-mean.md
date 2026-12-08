# ADR 0752: Weighted cross-validation sums its mean from mantissas and exponents

Status: accepted, 2026-12-08. Amends [ADR 0746](0746-whittaker-eilers-weighted-cv.md).

## Context

The review of ADR 0746 found that the final weighted mean can lose its digits. ADR 0746 summed
`(w/max w)(e/max|e|)²`: when the large error sits at a sample with a tiny weight, every term with
a real weight lands in the subnormals and keeps only a few bits. Samples near `10⁻¹⁶⁰` with one
sample of 1 weighted `10⁻³¹⁵` scored about `4·10⁻⁹` off (relative) in both languages.

A second probe for this ADR found that a gap's sample was not quite unused. The samples' power of
2 came from every sample, gaps included. Changing a gap's sample to `10⁶` changed the score's last
bit in 25 of 200 random cases; the C# test of this passed only by luck with its seed. And `10³⁰⁰`
at a gap beside samples near `10⁻³⁰⁰` scaled them all to 0, so the score was 0.

## Decision

- Each term `w e²` is held as a mantissa `m_w m_e²` and an exponent `k_w − k_max + 2k_e`, where
  `k_max` is the largest weight's exponent. The terms are summed relative to the largest even
  exponent among them, the weights relative to `2^k_max`, and the root of the ratio is scaled by
  half that exponent and the samples' power of 2 in one step. No term is subnormal unless it is
  `2⁻¹⁰²²` below the largest, where it no longer counts.
- With weights, the samples' power of 2 comes from the samples weighted above 0 only. Python sets
  the gaps' samples to 0 first; C# skips them for the peak and never reads their scaled values.

## Consequences

- The case above agrees with exact leave-one-out refits to `10⁻¹⁴`; weights near the largest
  double still work. A gap's sample now leaves the score unchanged to the bit (tested over 40
  seeds in both languages), and `10³⁰⁰` at a gap gives the score without it.
- The test helper took its root of an exact rational in doubles, which underflowed and hid the
  first error; it now takes the root at a normal scale.
- 3 new vectors, all from exact rationals: the subnormal terms, weights near `10³⁰⁸`, the huge
  gap sample.
- Mutants 9 of 10. Killed: `k_max = 0` (a surviving mutant of ADR 0746's `wmax = 1`), no even
  exponent, terms not relative to the top, the error's mantissa used once, the gap scale in both
  languages. The survivor was C#'s zeroing of the gaps' scaled samples, which are never read; it
  was removed.
