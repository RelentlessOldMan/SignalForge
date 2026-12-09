# ADR 0768: PM deviation

Status: accepted, 2026-12-08.

## Context

ADR 0767 measured AM depth and FM deviation from the samples alone. PM, the third analog
modulation of ADR 0764, had no matching measurement. Its peak phase deviation can exceed π,
where the principal angle that `pm_demodulate` returns wraps, so it needs an unwrapped phase.

## Decision

- One function in `modulation` (C# `Modulation`): `pm_deviation(samples)`, the peak phase
  deviation in radians, `(p_max − p_min)/2`.
- The phase is unwrapped by summing the discriminator's angles: `p[0] = 0`,
  `p[n] = p[n−1] + a[n]`, summed left to right, `a[n]` the angle from `y[n−1]` to `y[n]` taken
  exactly as `fm_deviation` and `fm_demodulate` take it (power-of-2 scaling, `atan2(im + 0, re)`,
  in `(−π, π]`). This holds while the phase moves less than π between samples, which any PM
  signal sampled well above its message bandwidth does; a deviation of 10 rad on a 40-sample
  tone is measured to rounding.
- Half the spread, so a constant carrier phase and the amplitude do not change it. A carrier
  offset is a ramp in the phase and is not removed: a steady tone at fs/4 gives π per four
  samples of record. Removing an offset is the caller's, as is choosing a record that holds the
  message's peaks.
- At least 1 sample, every one finite and nonzero; one sample has no angles and gives 0.

## Consequences

- 12 new vectors in `analog_modulation.json`, 4 of them errors. The expected values sum the
  60-digit decimal angles of exact products in decimal; hand checks give π/2 for a swing of a
  quarter turn each way, π for the fs/4 ramp, for half turns with signed zeros and for real
  samples, 0 for one sample.
- Unit tests in both languages: the deviation of `pm_modulate` recovered at 0.3, 2.5 and 10 rad
  and two carrier phases, exact invariance under powers of 2, and the argument rules. 20 Python
  tests fail on the old code.
- Mutants 13 of 13.
