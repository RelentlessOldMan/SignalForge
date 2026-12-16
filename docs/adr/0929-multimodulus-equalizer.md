# ADR 0929: Multimodulus equalizer

Status: accepted, 2026-12-16.

## Context

The constant-modulus equalizer (ADR 0074) opens the eye blind but keeps whatever rotation the
channel gave, so a carrier loop must follow it. The multimodulus algorithm (Yang, Werner and
Dumont, 2002) splits the constant-modulus cost into the real and imaginary axes; that cost is
not rotation-invariant, so the same loop also takes out the phase, up to a quarter turn. The
status listed equalizers beyond the constant-modulus form as not built.

## Decision

- `mma_equalizer(samples, num_taps, step, *, samples_per_symbol=1, center=None, modulus=0.5,
  initial_taps=None)`, C# `Sync.MmaEqualizer`, with the constant-modulus equalizer's arguments,
  checks and `Equalization` result.
- The two share one private loop, given the error as a function of the output and `R`; only the
  error differs: `re(y)(R − re(y)²) + j·im(y)(R − im(y)²)`.
- The default `R = 1/2` is the dispersion constant of unit-energy QPSK per axis, as the
  constant-modulus default of 1 is for unit-magnitude PSK.
- Vectors from a stdlib generator derived from the constant-modulus one: step 0, a one-tap real
  gain, symbols already on the moduli and zero input by hand, and the recurrence for the rest.

## Consequences

- The quarter-turn ambiguity is left, as for any blind method on a square constellation; a
  preamble or differential coding resolves it.
- For 8-PSK and other constellations off the square grid the per-axis moduli are not constant,
  so the error does not vanish on the constellation; such callers keep the constant-modulus form.
