# ADR 0932: Rician Doppler fading

Status: accepted, 2026-12-16.

## Context

`doppler_fading` (ADR 0931) is Rayleigh: no path dominates. With a line of sight, as in most
satellite, vehicle-to-vehicle and indoor links, the gain is Rician and still changes with every
sample; `rician_fading` holds it for a block. ADR 0931 left the line-of-sight term out.

## Decision

- `rician_doppler_fading(samples, doppler_hz, sample_rate, k_factor, *, seed, los_angle=0.0,
  num_sinusoids=16)` in the channel module, C# `Channel.RicianDopplerFading`.
- The gain is `√(K/(K+1))` times one sinusoid at `los_angle` with phase 0, plus `√(1/(K+1))`
  times the `doppler_fading` gain, built from the two existing functions so it inherits their
  cycle reduction and draws. The line of sight has unit power, the scatter mean power 1, so
  the total has mean power 1 and the `K` factor is the ratio of the two, as in `rician_fading`.
- The line-of-sight phase is 0, not drawn: a phase is a constant rotation the user can apply,
  and a fixed one keeps `K = ∞` deterministic, which the shared vectors test.
- `K = ∞` draws nothing, as in `rician_fading`.

## Consequences

- Vectors cover `K = ∞` and the invalid arguments; tests check `K = 0` against
  `doppler_fading`, the mix against its parts and the autocorrelation
  `K/(K+1)·e^{j2π f₀ k} + J₀(2π fd k/fs)/(K+1)` over 4000 draws.
- The draws differ between Python and C#, as for every seeded impairment.
