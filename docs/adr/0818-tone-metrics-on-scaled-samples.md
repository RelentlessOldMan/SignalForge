# ADR 0818: Tone metrics, SFDR and two-tone IMD on scaled samples

Status: accepted, 2026-12-11. It extends ADRs 0813 to 0817, from the review of ADRs 0119 to 0140.

## Context

`tone_metrics`, `sfdr`, `two_tone_imd` and the two-tone intercepts (`ip2`, `ip5`, `ip7`) group the
bin powers `psd·Δ` of one Welch spectrum of the samples as given. Those powers leave the doubles at
both ends:

- Samples near `2^−520` give bin powers near `2^−1040`, subnormal: the SNR of a tone with a
  harmonic and noise read 78.0 dB for 76.9, and THD, SFDR and the IMD dBc were off in the sixth
  digit. Near `2^−540` every bin is 0 and the measurement raised "no signal power".
- Samples near `2^−500` at `2^50` Hz bins give normal powers but a subnormal density, so the
  powers lost their digits on the way through the PSD.
- Samples near `2^500` at `2^−40` Hz bins give an overflowing density, and the measurement raised
  though every power is a normal double; two-tone tones near `2^511` gave `inf` frequencies.

## Decision

- The samples are divided by the power of 2 of their largest real or imaginary part, exactly,
  before the spectrum is taken, so the largest scaled part lies in `[1, 2)`. Samples that are
  not all finite, or all 0, are taken as given, so the old errors stand.
- The grouping, the floor at `10⁻²⁰` of the total, the centroids and every ratio work on the
  scaled powers: ratios and frequencies are unchanged by the scale, to the bit.
- Each reported power is scaled back once by `2^(2e)`. It is 0 or `inf` only when the power itself
  is; a spectrum whose total would scale back to `inf` is still `invalid_argument`.
- An absolute level in dB, the two-tone intercept, is the old `10·log10` of the scaled-back power
  where that is a normal double, and otherwise the log of the scaled power plus `2e·log10 2`.

## Consequences

- Four vectors by hand from the closed forms already used: the `real_rectangular` input at
  `2^−500` amplitude on `2^50` Hz bins for `tone_metrics` and `sfdr`, at `2^500` on `2^−40` Hz
  bins for `tone_metrics`, and `equal_tones_cubic` at `2^511` for `two_tone_imd`.
- Tests in both: real, complex and purely imaginary samples scaled by `2^−560` to `2^300` give
  every power times `2^(2e)` exactly and every dB value to rounding; the intercept moves by
  `20e·log10 2` dB.
