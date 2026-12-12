# ADR 0815: Entropy, contrast and the band ratios on tiny bins

Status: accepted, 2026-12-11. It extends ADRs 0813 and 0814, from the review of ADRs 0119 to 0140.

## Context

Spectral entropy, spectral contrast, the band energy ratio and the harmonic-to-noise ratio still
took their bin powers `psd·Δ` from `_bins`/`Bins` as given. On a PSD near `2^−1000` at `2^−60`
Hz spacing those powers are subnormal and keep only a few bits: the band energy ratio and the
harmonic-to-noise ratio gave 2 for 2.0000009518, contrast's peak and valley and entropy's shares
were off in the seventh digit. Contrast and the band energy ratio also multiplied each density by
its overlap with the band, which underflows the same way.

## Decision

- All four take the scaled bins of ADR 0813: entropy and contrast their densities, the
  harmonic-to-noise ratio the scaled powers, whose two sums are scaled back by `2^s` only as
  outputs; its ratio and dB value come from the scaled sums.
- Contrast divides the overlaps by the power of 2 of the largest, exactly; each of its two means
  divides the densities it takes by the power of 2 of the largest of them, and scales the mean
  back. One common power of 2 would not do: a valley `2^−1400` below the peak would underflow to
  0, as a first try showed against the tests of ADR 0809.
- The band energy ratio divides the overlaps by the power of 2 of the largest, and each side's
  densities by the power of 2 of that side's largest, for the same reason. `low` and `high` are
  scaled back; `ratio` is the scaled quotient times `2^(eh − el)`, and `ratio_db` takes the same
  shift, `10 (log10 h − log10 l + (eh − el) log10 2)` when the quotient is not a normal double.
- Every scaling is by a power of 2, so each result is the old one to the bit wherever no power
  or product was subnormal, except a subnormal `ratio`, which may now round twice.

## Consequences

- Four vectors by hand in exact fractions: two bins `2^−60` Hz wide on a PSD near `2^−1000`.
- Tests in both: powers of 2 on the axis and the PSD, with and without a band, including spacing
  `2^−1068` and a PSD near `2^1021`, scale each result exactly; entropy's value in nats shifts by
  `j ln 2` and is compared to `10⁻¹²`.
- The remaining callers of `_bins`/`Bins` are listed in `docs/status.md`.
