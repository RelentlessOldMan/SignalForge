# ADR 0939: FM stereo pilot level

Status: accepted, 2026-12-16.

## Context

`fm_stereo_pilot_phase` (ADR 0937) always returns a phase, locked or not. A receiver has to know
whether a pilot is there and the loop has it, to switch between stereo and mono.

## Decision

- `fm_stereo_pilot_level(signal, phase, smoothing)`, C# `Modulation.FmStereoPilotLevel`: the
  in-phase detector `z = (2x)·sin φ`, the quadrature partner of the loop's `x·cos φ`, through a
  one-pole average `y ← y + s·(z − y)` from `y = 0`. Its mean is `a·cos(θ − φ)`, the pilot's
  amplitude when locked, so it reads in the composite's own units and the caller sets the
  threshold (for example half the expected `pilot_level`).
- `2x` first, then the sine: doubling is exact, so the order only matters at overflow, and it
  is fixed so the two languages agree there too.
- No threshold or hysteresis inside: the caller's choice, as the loop gains are.
- The shared vectors are the recursion evaluated in a stdlib generator; independently, phases of
  0 and ±π/2 (sines of exactly 0 and ±1) give running sums worked by hand.

## Consequences

- Tests check that a loop locked on a composite reads the pilot level to 2e-3, that a composite
  with no pilot reads under 0.02, and that a phase a quarter turn off reads about 0.
- RDS is not built.
