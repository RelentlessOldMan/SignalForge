# ADR 0923: BPSK carrier loop

Status: accepted, 2026-12-16.

## Context

SignalForge had decision-directed carrier loops for QPSK, 8-PSK, 16-PSK and the QAM orders, but
none for BPSK, the simplest link and the one `bpsk_map` produces. Running the QPSK loop on BPSK
symbols locks to a multiple of π/2, which can leave the symbols on the imaginary axis.

## Decision

- `bpsk_carrier_tracking(symbols, kp, ki, *, phase=0.0)`, C# `Sync.BpskCarrierTracking`, in
  `sync` / `Sync` beside the other carrier loops, returning `CarrierRecovery`.
- The shared carrier-loop recurrence (ADR 0044) with the decision `sgn(r.re)`, `+1` at 0, so the
  detector is `sgn(r.re)·r.im`, the decision-directed form of the Costas loop. It keeps the
  arguments, checks, result and overflow behaviour (ADR 0895) of the other loops.
- Its slope is `|z|` rather than `√2·|z|`, so `pi_loop_gains` takes `detector_gain = A`.
- Vectors from a stdlib generator: one and two symbols by hand, a static rotation checked against
  `φ ← φ + kp·A·sin(θ − φ)`, and the recurrence for a frequency offset, a rotation near π and ties.

## Consequences

- The loop locks to a multiple of π; resolving the sign is the caller's (a preamble or
  differential coding).
