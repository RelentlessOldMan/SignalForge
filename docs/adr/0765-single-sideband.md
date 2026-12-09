# ADR 0765: Single-sideband AM

Status: accepted, 2026-12-08.

## Context

ADR 0764 added AM with carrier, FM and PM, and left suppressed-carrier and single-sideband AM
out because they need a coherent reference. At complex baseband a single-sideband signal is
already in the library: the analytic signal (ADR 0185) holds only a real message's positive
frequencies, its conjugate only the negative ones.

## Decision

- Two functions in `modulation` (C# `Modulation`): `ssb_modulate(message, sideband="upper")`
  and `ssb_demodulate(samples, phase=0.0)`. C# takes the sideband as a `Sideband` enum,
  `Upper` or `Lower`; the vectors name it `"upper"` or `"lower"`.
- The upper sideband is `analytic_signal(x)`, the lower its conjugate, so `Re y = x` to rounding
  in both. The Hilbert part is circular, as the analytic signal's FFT is; a caller that wants a
  linear one pads the message. DC and the half-rate bin keep weight 1 and carry no Hilbert part.
- `analytic_signal` refuses an empty record; `ssb_modulate` returns no samples for one, as the
  other modulators do. A Hilbert part past the doubles (a near-largest square wave can reach
  about `(2/π)·ln N` times its height) is refused rather than returned as `inf`.
- The demodulator is coherent: `I·cos φ + Q·sin φ`, `Re(y·e^{−jφ})`, with the carrier phase φ
  given. It recovers either sideband, since both have the message as their real part. Carrier
  recovery is left out, as for the other coherent detectors (the link's loops cover that). A
  result past the doubles is refused.
- Suppressed-carrier double-sideband AM needs no function: it is the message itself as complex
  samples, and `ssb_demodulate` is its coherent detector too.

## Consequences

- 19 new vectors in `analog_modulation.json`, 6 of them errors. The analytic signals come from a
  70-digit decimal DFT with Marple's weights; residues below `1e-50` (where the exact value is
  0) are written as 0. The tones are also checked against `e^{±jθ}` and `−j·e^{jθ}` by hand.
- Unit tests in both languages: the conjugate relation exactly, the vanishing negative (or
  positive) frequencies, the coherent round trip at four carrier phases, empty input and the
  argument rules.
- Mutants 11 of 11.
