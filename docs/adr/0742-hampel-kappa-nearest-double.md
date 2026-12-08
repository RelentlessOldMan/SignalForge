# ADR 0742: The Hampel filter's κ is the nearest double

Status: accepted, 2026-12-07. Amends ADR 0235.

## Context

ADR 0235 set `κ = 1/Φ⁻¹(3/4) = 1.482602218505602`, the value of `1/NormalDist().inv_cdf(0.75)`.
In decimal at 40 digits `1/Φ⁻¹(3/4) = 1.48260221850560186…`, whose nearest double is
`1.4826022185056018`; the old constant is the next double up, one ulp high, because
`inv_cdf` is not correctly rounded. Found while writing the generator for wavelet denoising,
which computes `κ` in decimal. A sample whose deviation is that one ulp from the limit was
decided against the exact rule: `[-1, 1.482602218505602, 0]`, length 3, threshold 1 (median 0,
MAD 1) kept its middle sample, which lies above `κ·MAD` and should be replaced.

## Decision

- `κ = 1.4826022185056018` in both languages, the double nearest `1/Φ⁻¹(3/4)`.
- The generator computes `κ` from the normal distribution in decimal (bisection on `Φ` with a
  Taylor series for `erf` and Machin's `π`) instead of `statistics.NormalDist`, and checks the
  constant against it.

## Consequences

- Decisions change only where `|x − m|` lies within one ulp of `threshold·κ·MAD` at the limit.
- Tests and vectors `kappa_above` and `kappa_below`: deviations of `1.482602218505602` (replaced)
  and `1.4826022185056018` (kept), decided against the decimal value.
