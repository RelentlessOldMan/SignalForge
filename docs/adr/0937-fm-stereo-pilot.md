# ADR 0937: FM stereo pilot recovery

Status: accepted, 2026-12-16.

## Context

`fm_stereo_decode` (ADR 0936) uses the composite's own pilot phase, which a receiver does not
have: it has to find the pilot in what it receives, which starts at an unknown phase and is off
in frequency by the transmitter's and its own clock errors.

## Decision

- `fm_stereo_pilot_phase(signal, pilot_frequency, sample_rate, kp, ki)`, C#
  `Modulation.FmStereoPilotPhase`: a second-order loop on the real signal, detector
  `e = x·cos φ`, a proportional-plus-integral filter and a free-running word at the nominal
  pilot, wrapped like `fm_pll_demodulate` (ADR 0926). It returns the phase for each sample,
  the one used on that sample, before the update.
- `fm_stereo_demultiplex(composite, phase, pilot_level, taps)`, C#
  `Modulation.FmStereoDemultiplex`: the ADR 0936 decoder with the phase given. `fm_stereo_decode`
  is now this with the composite's own phase, so the two agree exactly.
- Two functions, not one decoder with seven arguments: the multiplier detector also sees the
  audio, so a receiver may band-pass the pilot before the loop and decode the unfiltered
  composite with the phase found. The caller chooses that filter, as the low-pass.
- The gains are the caller's, as in ADR 0926; the detector's slope is half the pilot's
  amplitude, so `pi_loop_gains` gives them from a bandwidth and damping.
- The shared vectors are the loop evaluated in a stdlib generator; independently, with no
  gains or no signal it is the nominal phase, and its first three steps are worked by hand.

## Consequences

- Tests check lock from a phase offset and a 20 Hz offset, the integral leaving a mean
  phase error under 5e-3 (a second-order bias of about 2e-3), the static error
  `asin(2 dω/(kp a))` without the integral to first order, and a round trip
  through the composite, the loop and a 127-tap low-pass to 0.01 with the pilot starting late.
- The phase error left by the audio leak is the caller's trade of loop bandwidth against lock
  time. Lock detection, a stereo/mono switch and RDS are not built.
