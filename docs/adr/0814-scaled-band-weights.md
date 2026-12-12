# ADR 0814: Flatness, crest, rolloff and irregularity on tiny bins

Status: accepted, 2026-12-11. It extends ADR 0813, from the review of ADRs 0119 to 0140.

## Context

ADR 0813 gave the bins their powers times `2^−s`, so a density is no longer lost where `PSD_k·Δ`
is subnormal, and moved occupied bandwidth, the moments and the shape to them. Flatness, crest,
rolloff and irregularity still formed their densities from the unscaled powers, and also
multiplied each density by its overlap with the band: on a `1e-303` PSD at `1e-20` Hz spacing
those products are subnormal too. Flatness gave 0, crest 1.58 for 1.74, and rolloff and
irregularity were off by percents.

## Decision

- The four take each bin's density as its scaled power over its width times `2^−s`, exactly.
- The overlaps are divided by the power of 2 of the largest, and the densities by that of
  theirs, exactly, before they are multiplied. Flatness's and crest's arithmetic mean is scaled
  back by the densities' power of 2. Rolloff's pieces and running sum stay scaled; its offset in
  a bin is scaled back by the overlaps' power of 2. Irregularity is a ratio, so nothing is
  scaled back.
- Every scaling is by a power of 2, so each result is the old one to the bit wherever no
  product was subnormal, before or after. Dividing the densities down also keeps rolloff's
  running sum finite on a PSD near the largest double, where the scaled overlaps alone (up to 2)
  would have let it overflow.
- Irregularity's "the band has no power" now asks whether any density in the band is positive,
  not whether a sum of products is: the products could underflow to 0.

## Consequences

- Four vectors by hand in exact fractions, flatness's geometric mean to 50 digits: two bins
  `2^−60` Hz wide on a PSD near `2^−1000`.
- Tests in both: powers of 2 on the axis and the PSD, with and without a band, including spacing
  `2^−1068` (subnormal widths) and a PSD near `2^1021`, scale each result exactly. Crest's dB
  value is a difference of logs and is compared to `10⁻¹³`.
- The remaining callers of `_bins`/`Bins` are listed in `docs/status.md`.
