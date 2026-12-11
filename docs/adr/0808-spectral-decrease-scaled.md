# ADR 0808: Spectral decrease on a scaled axis and PSD

Status: accepted, 2026-12-11. It amends [ADR 0130](0130-spectral-decrease.md), from the review of
ADRs 0119 to 0140.

## Context

`decrease = Σ (d_k − d_0) w_k δ/(m_k − m_0) / Σ d_k w_k` was formed from the axis and densities
as given. The decrease does not depend on the scale of either, but its parts do:

- A density step of `2^964` on `2^34` Hz bins times a width and a spacing is `2^1032`, past the
  doubles (decrease inf, not 3/4).
- A step of `2^−400` on `2^−600` Hz bins gives `2^−1600`, which underflows (decrease 0).
- On a narrow axis, densities near the largest double overflow once the axis alone is scaled up.

## Decision

- **The axis over `2^k`**: piece edges and the bin spacing, `k` the exponent of the farther band
  edge.
- **The densities over `2^e`**, `e` the exponent of the largest.
- Both are exact power-of-2 scalings and cancel in the quotient, so the decrease is the old one
  to the bit wherever nothing over- or underflowed.

## Consequences

- Three vectors by hand: a 0-then-step PSD at `2^964` on `2^34` Hz bins and at `2^−400` on
  `2^−600` Hz bins (both 3/4), and densities near the largest double on `2^−10` Hz bins (11/54),
  which needs the PSD scaling as well as the axis's.
- Tests in both that powers of 2 on the axis (to `2^±1000`) and the PSD change nothing, to the bit.
- Bin powers that underflow before the densities are formed remain an open lead shared with the
  other step-density measures.
