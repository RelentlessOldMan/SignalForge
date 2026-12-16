# ADR 0925: Early-late gate timing recovery

Status: accepted, 2026-12-16.

## Context

With Gardner (ADR 0043) and Mueller and Müller (ADR 0924) built, the early-late gate is the
third textbook timing detector: it compares the signal half a symbol before and after the
current estimate, weighted by the symbol, and needs no decisions and no previous symbol.

## Decision

- `early_late_timing(samples, samples_per_symbol, kp, ki, *, start=0.0, half_width=8)`, C#
  `Sync.EarlyLateTiming`, beside the other two, sharing their private loop, arguments, checks,
  PI update, step limits and `TimingRecovery` result.
- Detector `Re{conj(z_k)·(z(τ_k − sps/2) − z(τ_k + sps/2))}`: the data-weighted form, so the
  sign of the symbol cancels and complex constellations work without decisions. The spacing is
  fixed at half a symbol either side, the usual choice; a spacing argument can be added later
  without changing this default.
- The detector runs on the first symbol too: unlike the other two it does not need one before.
- Points outside the samples read as 0, as the kernel already defines.
- Vectors from a stdlib generator: two cases by hand on the sample grid (one with the early and
  late points outside), the rest the recurrence on sinc-shaped bursts.

## Consequences

- On shaped random data the detector carries pattern noise: with a raised-cosine pulse of
  excess bandwidth 0.35 at 4 samples per symbol and a loop bandwidth of 0.003, the measured
  jitter was about 0.03 samples and a bias of about 0.05 samples for BPSK, both growing with the
  loop bandwidth (0.1 and 0.2 at 0.01). Gardner has less of both; this one is for when a design
  calls for it.
