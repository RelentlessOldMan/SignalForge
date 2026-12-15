# ADR 0863: Gaussian pulse-shaping taps

Status: accepted, 2026-12-15.

## Context

GMSK (ADR 0861) builds its Gaussian-smoothed phase pulse in closed form, so it needs no filter
taps. GFSK, Bluetooth-style links, and anyone shaping their own frequency pulse need the Gaussian
filter itself as taps, the way `rrc_taps` gives the root-raised cosine.

## Decision

- `gaussian_taps(bt, samples_per_symbol, span_symbols)` in `dsp` (C# `Dsp.GaussianTaps`), laid out
  like `rrc_taps`: `span·sps + 1` taps centred on `t = 0`, the span even.
- `h(t) = exp(−(c·t)²/2)` with `c = 2π·BT/√(ln 2)`, the same `c` as GMSK, so `bt` is the 3 dB
  bandwidth in symbol rates: the transform is `exp(−f²·ln 2/(2·BT²))`, `1/√2` at `f = BT`.
- Scaled to unit sum, not unit energy: a frequency-pulse filter must keep the frequency deviation,
  so a constant passes unchanged.
- `c` computed first and squared as `u·u` with `u = c·t`, so a huge `bt` gives zeros away from the
  centre (`exp(−∞) = 0`) rather than `∞·0`; `c` overflowing is rejected, as in GMSK.
- Vectors from the formula in 60-digit decimal, with a check in the generator that the transform
  at `BT` is `1/√2`; a three-tap case by hand.

## Consequences

- A GFSK modulator can be built from `gaussian_taps` and the FSK slice. A truncation span is the
  caller's choice; at `BT = 0.3` a span of 4 symbols leaves end taps about 3.5e-5 of the peak.
