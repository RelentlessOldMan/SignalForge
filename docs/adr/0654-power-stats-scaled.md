# ADR 0654: Power statistics scale the samples by a power of 2

Status: accepted, 2026-11-30.

## Context

`power_stats` squared each sample, then took the mean, the peak and its index, the RMS and the
peak amplitude from those squares. A parity probe with every sample times `2^−540` found the
squares underflowing to 0: the peak amplitude and peak index came out 0 and the PAPR NaN in both
languages, though every sample was a normal double. Near the top of the doubles the squares
overflowed, so the RMS and peak amplitude were `+∞`, and so was the mean sample when the sum of
the samples overflowed. The PAPR and the peak index do not depend on the scale of the samples;
the RMS, the peak amplitude and the mean sample are proportional to it, and the powers to its
square.

## Decision

With `e` the exponent of the largest real or imaginary part (`2^e ≤ |part| < 2^(e + 1)`, 0 when
every sample is 0), the samples are multiplied by `2^−e`, both parts separately, before the
squares, the sums and the peak search. The PAPR and the peak index come from the scaled samples;
the RMS, the peak amplitude and the mean sample are multiplied by `2^e`, and the mean and peak
power by `2^(2e)`, at the end. A power or RMS past the doubles is `+∞`; one below them rounds
to the nearest double, which can be 0. Scaling by a power of 2 commutes with rounding, so the
results only change where they used to overflow or underflow: a sample far smaller than the
largest can lose bits in the subnormal range, where it is far below the rounding of the sums.

## Consequences

- Three hand-derived vectors: a sine at `2^−540`, real samples at `2^1023` (the sum overflowed)
  and complex samples at `2^1000`. All three failed in both languages before.
- Mutation checks: not scaling, scaling the mean power by `2^e` instead of `2^(2e)`, not scaling
  the mean sample back, or one of its parts, and squaring the peak amplitude back each failed at
  least two vectors.
