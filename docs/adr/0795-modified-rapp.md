# ADR 0795: Rapp's amplifier with AM/PM (the modified Rapp model)

Status: accepted, 2026-12-09. It goes with the Saleh, Rapp and Ghorbani models,
[ADR 0114](0114-amplifier-models.md) and [ADR 0646](0646-ghorbani-amplifier.md).

## Context

Rapp's model has no phase shift, but the solid-state amplifiers it describes do turn the phase
near saturation, most at millimetre waves. Amplifier models for 60 GHz and 5G evaluations keep
Rapp's AM/AM and add an AM/PM of the same saturating shape, `Φ(r) = α r^q/(1 + (r/β)^q)`, giving
`α` in degrees. Some forms give the numerator and denominator their own powers.

## Decision

- **The API.** Python `modified_rapp_amplifier(samples, gain, saturation, smoothness,
  phase_scale, phase_saturation, phase_power)` in `channel`; C#
  `Channel.ModifiedRappAmplifier(samples, gain, saturation, smoothness, phaseScale,
  phaseSaturation, phasePower)`. No defaults, as for the other models.
- **The amplitude** is `rapp_amplifier`'s output, unchanged: with `α = 0` the result equals it
  exactly.
- **The phase** is `Φ(r) = α r^q/(1 + v^q)`, `v = r/β`, for `v ≤ 1`, and `α β^q/(1 + v^{−q})`
  above, so a large drive reads the limit `α β^q` instead of `∞/∞`. At `r = β` the phase is half
  its limit. `y = rapp(x)·e^{jΦ(r)}`. `Φ` is in radians, as the other models have it: published
  sets in degrees must be converted. A `β^q` past the doubles gives a non-finite output, as the
  formula's limit does.
- **One power.** The numerator and denominator share `q`, as in the 60 GHz set the tests use
  (`q = 4`); with two, a larger numerator power would let the phase grow without bound. Two
  powers are left until asked for.
- **The rules.** Rapp's (`g`, `A_sat`, `p` positive and finite), `α` finite of any sign, `β` and
  `q` positive and finite. The phase arguments are checked first. Otherwise `invalid_argument`.
  Samples are not checked: `x = 0` gives 0 and a NaN sample NaN.

## Consequences

- **Vectors.** Hand arithmetic from the formulas in `vectors/generators/modified_rapp.py`, in
  the direct form, with a drive of `1e300` by the limits.
- **Tests.** The amplitude against `rapp_amplifier`, the phase against the formula and by hand,
  the branches meeting at `r = β`, and `am_am_pm` reading both curves back.
