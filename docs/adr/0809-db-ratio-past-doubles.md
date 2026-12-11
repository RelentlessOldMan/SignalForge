# ADR 0809: dB ratios past the doubles

Status: accepted, 2026-12-11. It amends [ADR 0133](0133-spectral-contrast.md),
[ADR 0134](0134-band-energy-ratio.md) and [ADR 0143](0143-harmonic-to-noise.md), from the review
of ADRs 0119 to 0140.

## Context

`spectral_contrast`, `band_energy_ratio` and `harmonic_to_noise` gave their dB value as
`10 log10(num/den)` from the rounded quotient. Both parts are finite and positive, so the dB value
always is, but the quotient need not be:

- A ratio past the largest double (`2^1000` over `2^−1000`) gave +inf dB, a value the
  conventions reserve for a zero denominator.
- A ratio that rounded to 0 gave −inf dB in C# and raised `ValueError` (math domain error) in
  Python.
- A subnormal ratio kept only a few bits, so its dB was off in the fourth digit.

## Decision

The dB value is `10 log10(num/den)` when the quotient is a normal double, so every result that
was right before is unchanged to the bit, and `10 (log10 num − log10 den)` otherwise. The `ratio`
field stays the rounded quotient: it is a double and can be ∞ or 0 when the true ratio is past
the doubles, which the dB value then describes.

## Consequences

- Seven vectors by hand; the generators take the dB of an exact Fraction past the doubles from
  the logs of its integer numerator and denominator.
- Tests in both: PSDs of `2^±k` give `±20k log10(2)` dB for k to 1000.
- The measurements' dB helper (`sinad`, `snr_db`, `thd_db`) has the same form; it is a lead in
  `docs/status.md`.
