# ADR 0936: FM stereo decoding

Status: accepted, 2026-12-16.

## Context

`fm_stereo_composite` (ADR 0928) builds the multiplex but nothing took it apart, so a stereo
round trip, or the separation and crosstalk of a receiver, could not be measured.

## Decision

- `fm_stereo_decode(composite, pilot_frequency, sample_rate, pilot_level, taps)`, C#
  `Modulation.FmStereoDecode`, returning the `LeftRight` pair the mid/side functions use.
- Coherent, with the composite's own pilot phase: the receiver is taken to be locked to the
  pilot already. Recovering the pilot from a received signal (a phase-locked loop on 19 kHz)
  is a separate step, not built.
- The low-pass is the caller's FIR taps, not a filter the function designs: the cut-off,
  length and window trade audio bandwidth against pilot rejection, and the FIR designers are
  there. Both paths go through the same taps from rest, so their delays match.
- The demodulated side is `2·h * (c·sin 2θ)`, the factor 2 undoing the ½ average of
  `sin² 2θ`, and both are divided by `1 − p`, so with an ideal low-pass the decoded channels
  equal the ones that went in.
- The shared vectors are the formula evaluated in a stdlib generator; independently, for the
  pilot at an eighth of the rate and the eight-tap moving average the window takes out every
  sine, and the generator checks that constant channels come back exactly from sample 7 on.

## Consequences

- A round trip through `fm_stereo_composite`, `fm_stereo_decode` and a long low-pass gives the
  channels back, delayed by the filter and to its rejection.
- Pilot recovery, de-emphasis in the decoder (call `fm_deemphasis` on each channel) and
  RDS are not built.
