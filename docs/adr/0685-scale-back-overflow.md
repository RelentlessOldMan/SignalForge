# ADR 0685: Scale-backs past the doubles are ±inf without a warning

Status: accepted, 2026-12-02. Amends [ADR 0332](0332-detrended-fluctuation.md),
[ADR 0355](0355-aggregated-variance.md), [ADR 0633](0633-phase-steps-at-a-power-of-2-scale.md) and
[ADR 0663](0663-teager-aggregated-variance-scaled.md) in Python only.

## Context

Several measurements scale their samples by an exact power of two, compute, and multiply the
result back by a power of two at the end. When the true result is past the largest double, the
multiply back is `±∞`, which is right. But NumPy's `np.ldexp` also raises "overflow encountered
in ldexp", a `RuntimeWarning`. Under warnings-as-errors that is an exception on valid input, as
it was for Welch (ADR 0683's re-review).

A probe ran every vector case with warnings as errors. Three cases warned:
`aggregated_variance.pairs_huge`, `aggregated_variance.noise_high` and
`teager_energy.hand_huge`. A grep of every `np.ldexp` with a positive exponent and no
`np.errstate` found two more sites, each confirmed with a probe:

- `detrended_fluctuation`: the RMS of a random walk's detrended profile can exceed its largest
  sample (a walk scaled to 1.5e308 gives `+∞` at scale 256).
- `analytic_signal`: the Hilbert transform of a square wave peaks near 1.85 times the wave, so a
  wave at 1.5e308 has an imaginary part past the doubles.

The other positive-exponent sites scale down only, or scale back a result that cannot exceed
the input (ratios, a unit-scale solve).

## Decision

The four scale-backs run under `np.errstate(over="ignore")`. The values are unchanged; only the
warning is gone. C# has no warning to silence: `Math.ScaleB` already gives `±∞`.

## Consequences

- One test per function in each language: with warnings as errors (Python), the result has an
  infinity and equals the same samples times `2^−64`, measured, then multiplied back by
  `2^(64·p)` (p = 1 for an RMS or amplitude, 2 for a power). That is exact while the values stay
  normal.
- Each guard, set back to warn, fails exactly its own test.
- The vector probe now runs clean.
