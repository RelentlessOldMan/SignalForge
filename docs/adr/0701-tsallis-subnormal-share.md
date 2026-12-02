# ADR 0701: Tsallis terms of a share near the smallest double

Status: accepted, 2026-12-02. Amends [ADR 0565](0565-patil-taillie-diversity.md) and
[ADR 0568](0568-tsallis-diversity.md).

## Context

The Tsallis and Patil–Taillie diversities sum `p·expm1(b ln p)` over the shares, with
`b = q − 1` or `β`. The term is `p^(b + 1) − p`, between `−p` and `1 − p` for `b ≥ −1`. For a
share near `2^−1074` and `b` below about −0.95, `expm1(b ln p)` is past the doubles though the
term is not, so `[2^−1074, 1]` at order 0 gave `∞` instead of `K − 1 = 1`, in both languages.
Tsallis evenness, which divides the Tsallis diversity by its maximum, gave `∞` instead of 1.

## Decision

Where `p·expm1(b ln p)` is infinite, the term is `exp((b + 1) ln p)`: Python's `_tsallis_terms`,
C#'s `Measurements.TsallisTerm`. `p` is left out: `expm1` overflowing means `p^b` is over
`2^1024`, so `p` is below an ulp of `p^(b + 1)`. Every finite term is as before, so other
results do not change.

## Consequences

- Tests in both languages: `[2^−1074, 1]` at Tsallis order 0, 0.03 and 0.05 and
  Patil–Taillie `β` −1, −0.97 and −0.95, `[2^−1074, 1, 2^−1074, 2^−1074]` at order 0 (3), and
  Tsallis evenness at order 0 (1). Six failed on the old code in each language; 0.05 and −0.95
  already agreed.
- Mutants: removing the fallback, using `b` for `b + 1`, or testing for NaN instead of `∞` fails
  the tests in both languages, as does Patil–Taillie calling `expm1` directly in C#.
- Vectors: six cases, from the closed forms in 60-digit decimals.
