# ADR 0812: Inharmonicity on scaled heights and frequencies

Status: accepted, 2026-12-11. It amends [ADR 0140](0140-inharmonicity.md), from the review of
ADRs 0119 to 0140.

## Context

`(2/f0)·Σ h|t − m f0| / Σ h` was formed on the values as given, so three intermediates could
leave the doubles while the answer was ordinary:

- `Σ h`: two heights at the largest double gave a sum of inf, so NaN (Python) or 0 (C#) for 1/2.
- `m·f0`: a tone at `2^1023` of order 4 on a fundamental of `2^1022` gave inf for 4.
- `h·|t − m f0|`: a height of `2^100` on a spread of `2^1000 − 1` gave inf for about `2^1001`.

## Decision

- Divide the matched heights by `2^e` of the largest, exactly, and weight by their shares of
  the sum, which is at most the number of tones.
- Divide the tones and `f0` by `2^k`, `f0`'s power of 2 just above it, exactly, so `f0` lies in
  `[1/2, 1)` and `m·f` and the spreads stay near the size of the answer times `f`.
- The answer `2/f · Σ w|t' − m f|` is then inf only when the answer itself is past the doubles.

The shares are divided before the sum rather than once after it, so the result agrees with the
old one to rounding, not to the bit. Powers of 2 on the heights, or on the tones and `f0`
together, leave it unchanged to the bit.

## Consequences

- Three vectors by hand: heights at the largest double, an order past the doubles, a product
  past the doubles.
- Tests in both: powers of 2 on the heights and on the frequencies change nothing; an order past
  the doubles counts.
