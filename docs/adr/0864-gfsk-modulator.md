# ADR 0864: Binary GFSK modulator

Status: accepted, 2026-12-15.

## Context

GMSK (ADR 0861) is binary continuous-phase FSK at modulation index ½ with a Gaussian-smoothed
frequency pulse. Bluetooth (BT 0.5, h 0.28 to 0.35), DECT and many low-power radios use the same
pulse at other indices. The status list had "other modulation indices beyond MSK's ½" as not built.

## Decision

- `gfsk_modulate(bits, samples_per_symbol, bt, modulation_index)` in `modulation` (C#
  `Modulation.GfskModulate`): GMSK's phase with `π·h` in place of `π/2`,
  `φ = (π·h)·(S + Σ_k a_k·p(τ_k))`, the same exact closed-form pulse with no cut-off.
- `gmsk_modulate` becomes the `h = ½` case of one shared core. `π·½` rounds to `π/2` exactly and
  `π·h` is formed first, so GMSK's output, and its vectors, are unchanged bit for bit.
- `h` is positive and finite, as for `fsk_modulate`. Binary only: M-ary GFSK needs a level mapping
  and a choice of how `h` scales with the order, a later slice.
- `gmsk_demodulate` decides GFSK too while the phase turn over a symbol stays below π, so for
  `h < 1`; noiseless margins over every 9-bit pattern, at `sps = 2`: 0.29 rad at `BT = 0.5`,
  `h = 0.32`; 0.17 rad at `BT = 0.3`, `h = 0.35`. Vectors include two detector cases.
- Vectors from the GMSK generator's 60-digit decimal phase, scaled by `π·h` in decimal; the
  `h = ½` case is asserted equal to the GMSK case with the same bits.

## Consequences

- With a huge `h` (near 1e307) the phase overflows and the samples are NaN, as in
  `fsk_modulate`; recorded as a lead for both.
