# ADR 0891: the Hannah–Kay index and Rényi entropy at a large order

Status: accepted, 2026-12-15.

## Context

`hannah_kay_index` (ADR 0527) and `renyi_entropy` (ADR 0353) form `Σ p^α` over shares at most 1.
At a large `α` the sum underflows to 0: for shares of 0.4, from about `α = 800`. Python then
raised `math domain error`, from `pow(0, negative)` or `log(0)`, and C# returned infinity. The
true values are finite and tend to `1/max p` and `−ln max p`. The Hill number and Rényi
diversity already scale by the largest share (ADR 0877). A cross-language differential fuzz
that set scalar arguments to extremes such as `1e308` found it.

## Decision

- Where `Σ p^α` is below 2^-968, both functions use the largest share `m`:
  `Σ p^α = m^α t`, with `t = Σ (p/m)^α` from 1 to n. The logarithm is then
  `ln m · α/(1 − α) + ln t/(1 − α)`, split so that `α ln m` cannot overflow. The Hannah–Kay
  index is its exponential.
- A sum of at least 2^-968 is a normal double whose largest term carries it. That path is
  unchanged, bit for bit.

## Consequences

- Both functions are finite and accurate at every finite order. At `α = 1e308` they give
  `1/max p` and `−ln max p`.
- New vectors: `hannah_kay_index.ramp_2000`, `tie_2000` (Decimal through the generator) and
  `ramp_alpha_huge` (by hand); `renyi_entropy.halves_alpha_4000`, `collision_alpha_4000` and
  `collision_alpha_huge` (by hand). Plus a test in each language for each function.
