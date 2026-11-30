# ADR 0637: Colored noise at a power-of-2 scale

Status: accepted, 2026-11-30. Amends ADR 0318.

## Context

`color_noise` shapes the samples through a DFT. A DFT bin is a sum of up to `N` samples, so
samples near the largest double overflowed it, and the output was NaN even when the true output
was in range: `[3, −1, 3, −1]·2^1021` at exponent 0 should give
`[2, −2, 2, −2]·2^1021`. Both languages had this fault. A scale probe of the modules outside
the measurement module found it.
Small samples were not a fault: down to 2^−1020 the output agreed with the scaled-up result to
a few ε, and below that the output is itself subnormal.

## Decision

The shaping is linear, so the samples are scaled by `2^−s`, with `s` the exponent of the largest
magnitude (bringing it into [1, 2)), shaped, and the output scaled by `2^s`. Both scalings are
exact. All-zero samples give zeros.

## Consequences

- Results are unchanged for samples whose largest magnitude is in [1, 2), and otherwise can
  differ in the last bits.
- An output past the largest double (a large negative exponent over many samples) is ±inf.
- Limitation: an output sample below the smallest normal double comes out subnormal or 0, as
  any double result would.
- New vectors: `color_noise.pink_huge` and `.pink_tiny` (`pink_even` times 2^1021 and 2^−1000,
  the generator's own shaping times the power of 2), `.near_max_by_hand` and
  `.brown_near_max_by_hand`. The three near the top failed in Python before the change.
  Mutation checks, in each language: no scaling failed those 3, and not scaling back failed 6.
