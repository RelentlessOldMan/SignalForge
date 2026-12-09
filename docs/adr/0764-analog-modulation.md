# ADR 0764: Analog modulation

Status: accepted, 2026-12-08.

## Context

The brief lists AM, FM and PM. The library had FSK (ADR 0054), a real FM tone (ADR 0306), the
analytic signal and the instantaneous frequency, but no modulator that takes a message, and no
demodulator that returns one. The rest of the library works at complex baseband
(conventions: Complex baseband), so the analog forms do too: the carrier is implied by the
signal's `center_frequency`, and `frequency_shift` or `ring_modulate` can move a result.

## Decision

- Six functions in `modulation` (C# `Modulation`): `am_modulate(message, modulation_index)`,
  `am_demodulate(samples, modulation_index)`, `fm_modulate(message, deviation, sample_rate)`,
  `fm_demodulate(samples, deviation, sample_rate)`, `pm_modulate(message, deviation)` and
  `pm_demodulate(samples, deviation)`.
- AM is double sideband with carrier, `1 + μ·x[n]`, demodulated by its envelope,
  `(|y| − 1)/μ`. The envelope does not depend on the carrier phase, so no carrier recovery is
  needed. Suppressed-carrier and single-sideband forms need a coherent reference and are left
  out.
- FM's phase in cycles is `S[n]·r`, `S[n]` the running sum of the message including sample `n`
  and `r = f_d/fs`. Including sample `n` makes the discriminator, which takes the angle from
  `y[n−1]` to `y[n]` with `y[−1] = 1`, the exact inverse. The phase is reduced by its exact
  remainder before the cosine and sine (ADR 0667), so long or loud messages keep their
  accuracy; only `S[n]` itself rounds.
- The discriminator scales each sample by a power of 2 before the product. It reads only
  angles, so huge or subnormal samples give the same answer as unit ones; the product of
  two samples near the largest double would otherwise overflow. `θ = 0` where either sample is
  0, and a −0 imaginary part counts as +0, so the angle is in `(−π, π]` and signed zeros do not
  give `±π`.
- PM is `e^{j·k·x}` and its detector the principal angle over `k`, with the same zero rules.
- Every scale is positive and finite. Messages are real and finite, received samples finite,
  real or complex, and both may be empty. A result or intermediate value past the doubles is
  refused, not returned as `inf`: none of these results has a meaningful infinity.

## Consequences

- 58 vectors in `analog_modulation.json`:
  - AM's `1 + μx` from fractions, rounded once;
  - FM's phase exactly from fractions, its cosine and sine in 60-digit decimal;
  - envelopes and angles in decimal from the exact products;
  - hand-checked quarter turns, half turns as `+π`, signed zeros, huge and subnormal samples, a
    phase of `2^59` cycles, and 28 error cases.
- Tests in both languages cover:
  - round trips;
  - AM under any carrier phase;
  - a constant message as a tone;
  - a frequency offset read by the discriminator;
  - exact invariance of FM to scaling `f_d` and `fs` together, and of both detectors to
    scaling the samples, by powers of 2;
  - the exact phase reduction, the zero rules and the argument rules.
- 96 Python tests fail on the old code. Mutants 18 of 18.
- Not done: suppressed-carrier and single-sideband AM, pre-emphasis and de-emphasis, and a
  carrier or phase-locked-loop demodulator.
