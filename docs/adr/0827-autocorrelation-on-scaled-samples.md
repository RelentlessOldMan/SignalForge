# ADR 0827: Autocorrelation on scaled samples

Status: accepted, 2026-12-14. It amends ADR 0148, from the review of ADRs 0141 to 0160.

## Context

`autocorrelation` summed the products of the samples as given, in both languages:

- Near the largest double the sum passed it before the `1/N`: `[1.5·2^511]·2` gave `inf` for
  lag 0, though the biased result is `1.125·2^1023`.
- Below the doubles each product lost digits, though the sum of 64 of them is a normal
  number: `(1 + 2^−20)·2^−520`, 64 times, lost its `2^−40` term.

The review's other example, `0` for samples `2^−540`, is the true result: `2^−1080` is below
the smallest double. It is not a bug.

## Decision

- The samples are divided by `2^s`, exactly, with `s` the exponent of the largest part (real or
  imaginary) when its size passes 250, and 0 otherwise. Each lag, after its divisor, is
  multiplied by `2^(2s)` once. A lag past the doubles is `inf`, and one below them rounds once.
- Within the band nothing changes: the results are the old ones to the bit.
- Python scales a complex value's parts one at a time, so that is exact too.

## Consequences

- Three vectors worked in Fractions: `huge`, `huge_complex` and `tiny_products`.
- Tests in both languages check the same values exactly.
- `cross_correlation` (ADR 0190) sums the same way. It is listed as a lead and not changed here.
