# ADR 0659: Spectral irregularity divides the densities by a power of 2

Status: accepted, 2026-11-30. Amends ADR [0132](0132-spectral-irregularity.md).

## Context

`spectral_irregularity` is `Σ (d_k − d_{k+1})² (w_k + w_{k+1})/2 / Σ d_k² w_k`, a ratio that does
not depend on the scale of the PSD. A parity probe with the PSD times `2^540` found both sums past
the doubles, `∞/∞`, NaN in both languages. At `2^−540` both underflow and the ratio was `0/0`,
NaN again; densities near the top of the doubles overflow in the jumps.

## Decision

With `e` the exponent of the largest density `d_k` in the band, the densities are multiplied by
`2^−e` after the power check and before the sums. Nothing needs scaling back. Scaling by a power
of 2 commutes with rounding, so results that were in range do not change, apart from a density so
far below the largest that it lands in the subnormals, where its square is already lost.

## Consequences

- Three vectors: the ramp at `2^540` and at `2^−540`, and the cut-band case at `2^1020`, all with
  exact-fraction expected values. All three failed in both languages before.
- Mutation checks: not scaling (Python) failed all three; scaling the density but not its
  neighbour in the jump (C#) failed eight.
