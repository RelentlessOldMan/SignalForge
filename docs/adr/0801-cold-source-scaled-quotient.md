# ADR 0801: The cold-source quotient with its exponents kept apart

Status: accepted, 2026-12-10. It amends [ADR 0792](0792-noise-figure-cold-source.md), from the
review of ADRs 0771 to 0797.

## Context

`noise_figure_cold_source` computed `T_e = P/(k·B·G) − T_s` by forming `k·B` and then
`k·B·G` first. Each product could leave the doubles before the quotient did.

- A subnormal `k·B` lost digits silently. `B = 10⁻³⁰⁰` makes `k·B` about `1.4·10⁻³²³`, three
  significant digits, and the noise figure came out wrong by tens of percent.
- A gain past the doubles (`G = 10³²⁰`) or below them was rejected, although `k·B·G` and the
  answer were ordinary numbers.

## Decision

- **The quotient.** `P/(k·B·G)` is formed from mantissas and exponents.
  - Each of `P`, `k` and `B` is split as `m·2^e` with `m` in `[½, 1)`. This is exact.
  - The gain `10^x`, `x = gain_db/10`, is one factor while `|x| ≤ 307`, where it is a normal
    double. Beyond that it is `10^(x/n)` taken `n = ⌈|x|/300⌉` times, each factor inside the
    doubles and split the same way. Rounding `x/n` costs about `|x|·2⁻⁵³·ln 10`, under
    `3·10⁻¹³` relative, as rounding `10^x` itself would.
  - The quotient of the mantissas is scaled back by `2^(e_P − e_k − e_B − Σe_G)`. Past the
    doubles it is infinite, below them 0 or subnormal.
  - Where `k·B`, `k·B·G` and the quotient are normal doubles, the products of mantissas round
    exactly as the old products did, so the result is the old one bit for bit.
  - `|x|` is clamped to 1000 first. Past that the quotient is 0 or infinite for any finite
    `P` and `B`, and the clamp keeps the number of factors small.
- **The rules.** The "gain too large" and "`k·B·G` not finite and positive" rejections are
  gone. A gain whose quotient is 0 in doubles gives `T_e = −T_s`, so `F = 1 − T_s/T₀`: with a
  290 K source `F = 0` is rejected, with a 0 K source `F = 1` is returned. A quotient past the
  doubles makes `F` infinite and is rejected, as before.

## Consequences

- Four new vectors by hand: a subnormal `k·B`, a gain past the doubles, one below them, and a
  gain past every double with a 0 K source. The three old error vectors still fail, now on `F`.
  Their notes are corrected (`kbg_overflows` said `k·B·G = 10²⁷⁷`; it is `1.4·10⁵⁷⁷`).
- Tests in both languages check the four cases against exact fractions.
