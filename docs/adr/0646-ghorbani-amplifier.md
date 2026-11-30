# ADR 0646: Ghorbani's amplifier model

Status: accepted, 2026-11-30. It goes with the Saleh and Rapp models,
[ADR 0114](0114-amplifier-models.md).

## Context

Saleh's model is a travelling-wave tube and Rapp's a solid-state amplifier with no phase
shift. Ghorbani and Sheikhan (1991) fitted a solid-state amplifier with both AM/AM and AM/PM,
each a saturating power law plus a linear term:
`A(r) = x₁r^{x₂}/(1 + x₃r^{x₂}) + x₄r` and `Φ(r) = y₁r^{y₂}/(1 + y₃r^{y₂}) + y₄r`.

## Decision

- **The API.**
  - Python: `ghorbani_amplifier(samples, x1, x2, x3, x4, y1, y2, y3, y4)` in `channel`.
  - C#: `Channel.GhorbaniAmplifier(ReadOnlySpan<Complex> samples, double x1, …, double y4)`.
  - The parameter names are the model's own; there are no defaults. The widely cited fit
    (8.1081, 1.5413, 6.5202, −0.0718; 4.6645, 2.0965, 10.88, −0.003) is used in the vectors,
    not checked against the paper, which was not read.
- **The form.** As in ADR 0114: 1-D samples, a real sample is `x + 0j`, the result is
  complex, `y = (x/r)·A(r)·e^{jΦ(r)}` with `r = |x|`, and `x = 0` gives `y = 0`. `Φ` is in
  radians. The fraction is `x₁r^{x₂}/(1 + x₃r^{x₂})` for `r ≤ 1` and
  `x₁/(r^{−x₂} + x₃)` for `r > 1` (the same for `y`), so a large drive gives the limit
  `x₁/x₃` instead of `∞/∞`. An amplitude past the doubles (`x₃ = 0` and a large drive)
  gives a non-finite output: `∞` times the unit phasor has a NaN part in both languages. A negative `x₄` makes `A` negative at a large drive: the output turns by π,
  as the formula says.
- **The rules.** `x₁ > 0` (the small-signal scale), `x₂ > 0` and `y₂ > 0` (so the fractions
  vanish at `r = 0`), `x₃ ≥ 0` and `y₃ ≥ 0` (so the denominators never reach 0), `x₄`, `y₁`,
  `y₄` any sign, all finite. Otherwise `invalid_argument`. Samples are not checked.

## Consequences

- **Vectors.** Hand arithmetic from the formulas in `vectors/generators/amplifier.py`, in the
  direct form for moderate `r` and the analytic limit for a drive of `1e300`.
- **Tests.** `am_am_pm` reads both curves back; a power law (`x₃ = 0`) and a pure gain check
  the special cases.
