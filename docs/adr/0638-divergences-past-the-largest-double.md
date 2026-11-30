# ADR 0638: Divergences past the largest double

Status: accepted, 2026-11-30. Amends ADRs 0407, 0413 and 0414.

## Context

The Kullback–Leibler and Jeffreys divergences take `ln(Pᵢ/Qᵢ)`. With `Q` = `[1, 1e-320]` the
quotient at the second value is about 5e319, past the largest double, so the result was inf,
though the true divergence is about 368. The Rényi divergence sums `pow(Pᵢ, α)·pow(Qᵢ, 1 − α)`.
At `α = 3` and `Qᵢ` near 1e-300 a term is about 1e600: Python's `math.pow` raised
`OverflowError` (not the `ValueError` bad arguments raise) and C# gave inf, though the true
value is about 690. The terms can also each be in range while their sum is not. Both languages
had these faults. They were found while moving the divergences' sums off a Python loop.

## Decision

- `ln(Pᵢ/Qᵢ)` stays the logarithm of the quotient, except where the quotient is inf; there it
  is `ln Pᵢ − ln Qᵢ`, whose two logarithms are in range and far apart, so the difference loses
  nothing that matters. A quotient below the smallest normal double loses a few bits, which
  moves its logarithm by far less than ε relative, so it is left as it is.
- The Rényi sum is taken as before. If it is not finite (a term or the sum overflowed, or a
  term is `0·inf`), it is taken again in log form: `tᵢ = α·ln Pᵢ + (1 − α)·ln Qᵢ` over the same
  terms, `m` the largest `tᵢ`, and the result `(m + ln Σ exp(tᵢ − m))/(α − 1)`, summed in order.

Each change applies only where the old form gave inf or raised, so every other result is the
same bit for bit.

## Consequences

- Where it applies, the log form's absolute error is about `ε·α·|ln Pᵢ|`, a few ε relative to
  the large result.
- New vectors, from the exact rational generators: `kl_divergence.ratio_past_max`,
  `jeffreys_divergence.ratio_past_max`, `renyi_divergence.term_past_max` and
  `.sum_past_max` (two terms near 2^1023.4 each). All 4 failed in Python before the change.
  Mutation checks, in each language: no difference of logarithms failed the 2 quotient cases,
  and no log form failed the 2 Rényi cases.
- Python's Rényi terms are now summed with `_ordered_sum` (ADR 0623), and match the old loop
  bit for bit on 1200 random inputs.
- Correction, later the same day: the vectorized Rényi terms took NumPy's power, which at
  orders 0.5 and 2 can differ from C `pow` in the last bit, so those results were not bit for
  bit as before after all. The terms now call `pow` for each value, and match.
