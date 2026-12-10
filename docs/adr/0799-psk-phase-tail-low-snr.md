# ADR 0799: The coherent PSK phase tail at very low Eb/N0

Status: accepted, 2026-12-10. It corrects the evaluation of `T(ψ)` used by `psk8_*_theory`
and `psk16_*_theory` ([ADR 0783](0783-psk16-theory.md)).

## Context

`T(ψ) = (1/2π)·∫₀^{π−ψ} exp(−k/sin²θ) dθ`, `k = (Es/N0)·sin²ψ`, was evaluated by Simpson's
rule on 4096 panels in `θ`. Near `θ = 0` the integrand rises from 0 to about 1 over a layer of
width about `√k`. Once that layer is narrower than a panel, the rule misses it. At −300 dB,
`psk16_ser_theory` gave 0.937424 for 15/16. The relative error was `8·10⁻⁵` at −100 dB and
`3·10⁻⁷` at −40 dB, against the `10⁻¹²` the conventions promise. 8-PSK was off by the same
amount.

## Decision

- For `k < 0.01`, substitute `t = cot θ`. Then `1/sin²θ = 1 + t²` and `dθ = −dt/(1 + t²)`, so
  `T(ψ) = (e^{−k}/2π)·∫_{cot ψ}^{∞} e^{−kt²}/(1 + t²) dt`.
- Split that integral at 0:
  - `∫₀^∞ e^{−kt²}/(1 + t²) dt = (π/2)·e^{k}·erfc(√k)`, which gives `erfc(√k)/4`;
  - the rest is `sign(cot ψ)·∫₀^{|cot ψ|}`.
- The finite integral has no layer: its integrand is smooth and bounded by 1. It is evaluated
  by Simpson's rule on 4096 panels.
- For `k ≥ 0.01`, keep the `θ` form, which is accurate there. The two forms agree to rounding
  at the threshold.
- `erfc` is `math.erfc` in Python and `SpecialFunctions.Erfc` in C#.

## Consequences

- Both forms are within `10⁻¹²` relative of the phase density's integral at every Eb/N0, and
  `T(ψ)` tends to `(π − ψ)/2π` as `Es/N0` falls.
- **Vectors.** `psk16_theory.py` and `error_rates.py` integrate the phase density directly and
  add cases at −300, −100, −60, −40, −30 and −20 dB.
- **Tests.** Both languages test against the expansion of the phase density for small `g`:
  `Ps = (M − 1)/M − √(g/π)·sin(π/M) − g·sin(2π/M)/2π + O(g^1.5)`. They also test the limits
  15/16, 7/8 and ½ at −300 dB.
