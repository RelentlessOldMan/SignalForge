# ADR 0928: FM stereo composite

Status: accepted, 2026-12-16.

## Context

Broadcast FM carries stereo as a multiplex: the sum of the channels at baseband, their
difference double-sideband suppressed-carrier on a 38 kHz subcarrier, and a 19 kHz pilot a
receiver doubles to recover the subcarrier. With pre-emphasis (ADR 0927) and `fm_modulate`
built, the multiplex is what stands between a pair of channels and a broadcast signal.

## Decision

- `fm_stereo_composite(left, right, pilot_frequency, sample_rate, pilot_level)`, C#
  `Modulation.FmStereoComposite`, returning the real composite to pass to `fm_modulate`.
- `y = (1 − p)(M + S·sin 2θ) + p·sin θ`, `M` and `S` the half sum and half difference, so
  channels within ±1 give a composite within ±1 and the pilot takes `p` of the peak (broadcast
  uses about 0.08 to 0.1). The pilot level is given, not defaulted.
- The pilot frequency is given (19 kHz in broadcast); the subcarrier is at twice it. It is
  reduced by the sample rate with `fmod` first, and the phase by the nearest whole cycle, as
  the tones do (ADRs 0666, 0667); aliasing of the subcarrier is the caller's.
- Pilot and subcarrier are sines starting at phase 0, so they cross zero together, the phase
  relation of the standard.
- Pre-emphasis is not applied: the caller emphasises the channels first, as transmitters do.
- A decoder is not built: separating the channels needs a low-pass and a pilot recovery
  (a band-pass or a loop), choices with no single answer.
- Vectors from a stdlib generator: the pilot at an eighth of the rate by hand (silence, mono,
  one channel, a pilot past the rate, a pilot of 2^1000), huge channels by hand, and the
  formula for the rest.

## Consequences

- A receiver multiplying by `2·sin 2θ` and averaging recovers `(1 − p)·S`, and by `2·sin θ`
  the pilot level `p`; the tests use this.
