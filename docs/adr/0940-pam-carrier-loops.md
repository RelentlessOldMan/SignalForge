# ADR 0940: 4-PAM and 8-PAM carrier loops

Status: accepted, 2026-12-16.

## Context

4-PAM and 8-PAM (ADRs 0775 and 0779) have mappers, hard and soft demappers and error rates,
but no carrier loop: every decision-directed loop so far (QPSK, BPSK, 8-PSK, 16-PSK and the
square QAMs) decides on the complex plane.

## Decision

- `pam4_carrier_tracking` and `pam8_carrier_tracking`, C# `Sync.Pam4CarrierTracking` and
  `Sync.Pam8CarrierTracking`: the shared carrier-loop recurrence with `d = (level(r.re), 0)`,
  as BPSK's loop (ADR 0923) with the multilevel decision. The level is the one the hard
  demapper's bits map to, written in the same form as the 16-QAM and 64-QAM decisions (one axis
  of each, rescaled to `√5` and `√21`), so the ties go the way the demappers send them.
- The arguments and result are those of every carrier loop, and a phase past the doubles turns
  the rest to NaN as ADR 0895 says for all of them.
- The shared vectors run the recurrence in a stdlib generator; independently, one-symbol cases
  are worked by hand, and a static rotation is checked against `φ ← φ + kp·s²·sin(θ − φ)`.

## Consequences

- Tests check that the detector is `|s|²·sin(θ − φ)` exactly, that the integrator removes the
  lag on a frequency offset, that the loop tracks through noise at Es/N0 28 dB without a bit
  error, and that it locks a multiple of π away.
- Like BPSK the loop cannot tell a turn of π: resolving it is the caller's (a known preamble or
  differential coding).
