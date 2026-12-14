# ADR 0832: Cross-correlation on scaled samples

Status: accepted, 2026-12-14. It amends ADR 0190, from the review of ADRs 0141 to 0160.

## Context

`cross_correlation` summed the products `x[n+k]·conj y[n]` as given, in both languages, as
`autocorrelation` did before ADR 0827. Two failures followed:

- **Overflow.** A product could pass the doubles though its lag does not. The polynomials
  `(1 + z)^2` and `(1 − z)^2` multiply to `(1 − z^2)^2`, so `x = a·[1, 2, 1]` and
  `y = a·[1, −2, 1]` have products up to `4a^2` but lags only up to `2a^2`. At `a = 1.25·2^511`,
  lag 0 was `−inf` for `−1.40·10³⁰⁸`.
- **Lost digits.** Products below the normal doubles lost the digits their sum keeps. With 64
  samples of `(1 + 2^−20)·2^−520` in each, lag 0 was a unit short.

## Decision

- `x` is divided by `2^sx` and `y` by `2^sy`, exactly. Each exponent is the exponent of its
  array's largest real or imaginary part when that passes ±250, and 0 otherwise.
- Each lag is scaled back by `2^(sx + sy)` once. Each array is scaled on its own, so a large
  `x` with a small `y` is handled too.
- Where neither exponent passes 250, the results are the old ones to the bit.
- Python shares the scale with `autocorrelation` (`_correlation_scale`). C# shares
  `CorrelationScale`.

## Consequences

- Two vectors in Fractions: `huge_cancelling` and `tiny_products`.
- Tests in both languages scale `x` up and `y` down, and the reverse, so neither side's scale
  can be dropped.
