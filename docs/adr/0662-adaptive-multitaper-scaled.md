# ADR 0662: The adaptive multitaper PSD iterates on scaled samples, without the sample rate

Status: accepted, 2026-12-01. Amends ADR [0079](0079-adaptive-multitaper.md).

## Context

Thomson's adaptive weights `w_j = λ_j / (λ_j·S + (1 − λ_j)·σ²/fs)²` square the eigenspectra. The
combined estimate is homogeneous of degree 1 in the eigenspectra and the noise together, so only
their ratios matter, but the squares leave the doubles long before the PSD does. A parity probe
found NaN in both languages with the samples times `2^±300` (PSD near `2^±600`, well in range),
with the sample rate times `2^±600`, and with the samples times `2^540`, where the PSD is past the
doubles and should be `+∞`.

## Decision

With `e` the exponent of the largest real or imaginary part (0 when all are 0 or one is not
finite), the adaptive path takes `|X_j[k]|²` and `σ²` of the samples times `2^−e`, without `/fs`,
iterates on those, and then divides by `fs` and multiplies by `2^(2e)`. The plain mean is
unchanged. Scaling by a power of 2 commutes with rounding; dividing by `fs` after the iteration
instead of before moves the result by rounding only.

## Consequences

- Five vectors, their expected values the generator's unscaled sums times `2^(2k − r)` by
  homogeneity: a tone at `2^300`, a complex chirp at `2^−300`, the tone at `2^540` (all `+∞`),
  and the sample rate times `2^−600` and `2^600`. All five failed in both languages before. The
  absolute tolerance is the unscaled one times the same power of 2.
- Mutation checks: `2^e` in place of `2^(2e)` (Python) and leaving out `/fs` (C#) each failed.
