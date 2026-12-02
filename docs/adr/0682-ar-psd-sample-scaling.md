# ADR 0682: Yule-Walker and Burg PSDs fit scaled samples

Status: accepted, 2026-12-01. Amends ADRs 0203 and 0204.

## Context

A review after ADR 0681 probed the AR PSDs with valid, finite samples at extreme scales.
`yule_walker_psd` and `burg_psd` failed in two ways:

- **Tiny samples** (largest part below about `2^−530`). The squares underflow. Yule-Walker then
  reports "r[0] must be positive" and Burg "the prediction errors vanish". At `2^−520`,
  Yule-Walker's density was already off by `4·10⁻¹⁰` relative from subnormal rounding.
- **Huge samples** (above about `2^511`). The squares overflow.

The density is often representable either way, for example with a matching sample rate. The
covariance method (ADR 0680) and Blackman-Tukey (ADR 0681) already avoid this.

## Decision

Both PSDs fit the samples divided by `2^e`, where `e` is the exponent of the largest real or
imaginary part. The density is multiplied back by `4^e`. A density past the largest double is
`+inf`, and one below the smallest is 0, as in ADR 0680.

- The AR coefficients don't change with scale, so the shape is unchanged.
- All-zero samples keep `e = 0`, so they give the same errors as before.
- `levinson`, `burg` and `ar_psd` themselves are unchanged. Their `σ²` is in the caller's
  units, so its underflow is genuine.

## Consequences

- A record scaled by `2^k` and a rate scaled by `2^j` give exactly the density times
  `2^(2k − j)` while everything stays normal. Tests in both languages check this, at
  `k = −540, −700, 520, 600`.
- Two vectors per suite, `tiny_complex` and `huge_real`, are existing records times `2^−540`
  and `2^600`. Their expected values are the stdlib densities of the unscaled records times
  the exact power of two.
- Any power of two would do for the divisor, as long as the same one is multiplied back (a
  mutant that shifts `e` by one passes, as it should).
