# ADR 0926: PLL FM demodulator

Status: accepted, 2026-12-16.

## Context

`fm_demodulate` (ADR 0764) is the quadrature discriminator: one angle between neighbouring
samples, with no memory. Receivers often use a phase-locked loop instead: its loop filter limits
the noise bandwidth, it holds through a dropout, and its integrator takes up a carrier offset.
The status listed PLL FM demodulators as not built.

## Decision

- `fm_pll_demodulate(samples, deviation, sample_rate, kp, ki)`, C# `Modulation.FmPllDemodulate`,
  in `modulation` / `Modulation` beside `fm_demodulate`, with its checks on `samples`,
  `deviation` and `sample_rate`, returning the message as real numbers.
- A second-order loop: the phase detector is the angle of the sample turned back by the loop
  phase (`atan2`, slope 1, no amplitude dependence, the sample scaled by a power of 2 first as
  in `fm_demodulate`), the filter the PI update the carrier loops use (`v += ki·e`,
  `w = kp·e + v`), and the output the frequency word `w` in units of the message.
- Gains are given, not derived: `pi_loop_gains` with detector gain 1 gives them from a loop
  bandwidth. No defaults, as for the other loops.
- The loop phase is reduced by `2π·round(φ/2π)` after every step, so long inputs do not lose
  precision; `round` is half to even in both languages, so both reduce alike.
- A zero sample gives no error, as in the discriminator; the check is explicit because turning
  0 back by a phase in the third quadrant gives `−0` parts and `atan2(+0, −0) = π`.
- Vectors from a stdlib generator: one sample and zero samples by hand, `kp = 1`, `ki = 0`
  against the discriminator written out, a first-order loop on a tone against
  `w·(1 − (1 − kp)^n)`, and the recurrence for the rest.

## Consequences

- The output lags a message that changes fast relative to the loop bandwidth; choosing the
  bandwidth is the caller's.
- Reducing the phase by floor rather than round gives the same output to rounding, so mutation
  testing cannot tell the two apart; round was chosen for the symmetric range.
