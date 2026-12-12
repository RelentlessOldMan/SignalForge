# ADR 0816: Slope, decrease, flux and variation on tiny bins

Status: accepted, 2026-12-11. It extends ADRs 0813 to 0815, from the review of ADRs 0119 to 0140.

## Context

Spectral slope, spectral decrease, spectral flux and spectral variation already divide their
widths and densities by powers of 2 (ADRs 0805 to 0808), but they took the densities as bin powers
`psd·Δ` from `_bins`/`Bins` divided by the bin widths. On a PSD near `2^−1000` at `2^−60` Hz
spacing those powers are subnormal and keep only a few bits: on two such bins the decrease gave
0.5 for 0.5000002380, the variation 0.2 for 0.2000002284, the normalized flux `357913941.33` for
`357914168.44`, and the slope and its level were off in the sixth digit, in both languages.

## Decision

- All four take their densities from `_densities`/`Densities` (ADR 0814), which form them from
  the scaled bins of ADR 0813 and are exact wherever the PSD is. Nothing after that changes: the
  scalings of ADRs 0805 to 0808 already keep the rest in range.
- Every result is the old one to the bit wherever no bin power was subnormal.

## Consequences

- Five vectors by hand in exact fractions, two bins `2^−60` Hz wide on a PSD near `2^−1000`:
  the slope `3(b − a)/(4w)` and level `(a + b)/2` of a step, the decrease `(b − a)/b`, the flux
  of the frame reversed with and without normalizing, and the variation
  `1 − 2ab/(a² + b²)`.
- Tests in both: powers of 2 on the axis and the PSD, with and without a band, including spacing
  `2^−1068` and a PSD near `2^1021`, scale each result exactly; the flux on an even power of 2 of
  the axis, so its square root is exact too. A slope past the doubles is infinite, as before.
- What remains on `_bins`/`Bins` (channel power, ACPR, NPR, `acpr_rrc`) is listed in
  `docs/status.md`.
