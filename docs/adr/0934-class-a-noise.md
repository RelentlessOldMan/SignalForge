# ADR 0934: Middleton Class A impulsive noise

Status: accepted, 2026-12-16.

## Context

Power lines, ignition, switching supplies and other receivers' interference make noise that
comes in bursts, far from Gaussian. Middleton's Class A model is the usual description for
narrowband receivers: a Poisson number of interferers is active, each adding Gaussian
power. Detectors and decoders tuned for Gaussian noise do badly in it, and the density is what
a detector that knows the noise uses for its likelihoods.

## Decision

- Two functions in the channel module, C# `Channel.ClassAPdf` and `Channel.ClassANoise`:
  the density of complex values, which the shared vectors test, and the seeded additive noise.
- Parameters as Middleton: the impulsive index `A`, the Gaussian-to-impulsive power ratio
  `Γ`, here `gaussian_ratio`, and the total power `P`. The complex, circular form: the density
  is of the complex value, not of each part.
- The infinite sum is cut at the first `m > A` with weight under `10⁻²⁰`, with the weights by
  the recurrence `wₘ = wₘ₋₁·A/m` from `e^−A`, so both languages sum the same terms in the same
  order. `A` is at most 100: `e^−A` stays a normal double, and past about 10 the noise is
  already close to Gaussian.
- The noise draws the term by inverting one uniform against the same cut weights, not by a
  library Poisson sampler, so both languages draw from the same distribution.
- `Γ = 0` (pure impulses, with a point mass at zero) and `Γ = ∞` (pure Gaussian, use `awgn`)
  are rejected.
- The vector generator checks its own density against an independent fact: integrated by
  Simpson's rule over `ln |z|²` it gives 1, and its second moment `P`.

## Consequences

- Tests check the large-`Γ` and small-`A` limits against Gaussians, and the noise's power and
  tail probabilities `Σ wₘ e^(−t/sₘ)` over 2·10⁵ draws.
- Middleton's Class B model (broadband interference) is not built.
