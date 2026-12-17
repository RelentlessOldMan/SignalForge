# ADR 0931: Doppler fading

Status: accepted, 2026-12-16.

## Context

`rician_fading` holds one gain for a block. A moving receiver sees a gain that changes with
every sample, its spectrum spread over the Doppler shift; carrier loops, equalizers and
interleavers are judged against that. The status listed time-varying channels as not built.

## Decision

- Two functions in the channel module, C# `Channel.SinusoidFading` and `Channel.DopplerFading`:
  - `sinusoid_fading(samples, doppler_hz, sample_rate, angles, phases)`, the deterministic sum of
    sinusoids `g[n] = M^(−1/2) Σ e^{j(2π ν cos(aₘ) n + pₘ)}`, with the cycles reduced to the
    nearest whole one before they become radians. With the angles and phases given, the two
    languages agree to rounding and the shared vectors test it.
  - `doppler_fading(samples, doppler_hz, sample_rate, *, seed, num_sinusoids=16)`, the Clarke
    model: `θ` and the phases drawn uniform, `aₘ = (2πm + θ)/M`. The random offset `θ` makes each
    angle uniform on its own arc of `2π/M`, and the arcs tile the circle (corrected from "uniform
    on the circle" by the review of ADRs 0927 to 0940), so the autocorrelation is `J₀(2π fd k/fs)` exactly, not only as
    `M` grows. The one-sided sum of Zheng and Xiao, with separate I and Q sums, was not chosen:
    a single complex sum is simpler to state and test, and gives the same autocorrelation.
- Sixteen sinusoids by default: enough for a near-Gaussian gain at little cost.
- `doppler_hz` is not reduced by the sample rate: a real Doppler is far below it.
- The gain has unit mean power. A line-of-sight term (Rician Doppler fading) is not built.
- Vectors from a stdlib generator: one and two sinusoids at a Doppler of fs/8, phases, samples
  and no Doppler by hand, and the formula for 8 and 16 sinusoids.

## Consequences

- Tests check the autocorrelation against `J₀` and the power against 1 over 4000 draws.
- The draws differ between Python and C#, as for every seeded impairment.
- The cost is `M` complex exponentials per sample.
