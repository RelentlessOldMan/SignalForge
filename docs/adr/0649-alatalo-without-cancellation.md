# ADR 0649: Alatalo's evenness formed without subtracting from 1

Status: accepted, 2026-11-30. Amends [ADR 0537](0537-alatalo-evenness.md).

## Context

Alatalo's evenness is `(N₂ − 1)/(N₁ − 1)`, and ADR 0537 formed it as
`(1/Σ s² − 1)/(exp(−Σ s ln s) − 1)`. When one share is near 1, both `1/Σ s²` and
`exp(−Σ s ln s)` are near 1, and each difference keeps only about `10^−16/ε` of its
digits, `ε` the total of the other shares. Past a ratio of about 2^53 both round to 0. A
parity probe with `[1, 1, 1e308, 1]` gave `ZeroDivisionError` in Python and NaN in C#, where
the true value is about 0.0028. At `[1, 2^60, 1]` both languages gave a wrong finite value.

## Decision

With `rᵢ` the sum of every value but `xᵢ`, `T` the total, `sᵢ = xᵢ/T`:

- `N₂ − 1 = (1 − Σ s²)/Σ s² = Σ sᵢ(rᵢ/T) / Σ s²`, since `1 − sᵢ = rᵢ/T`.
- `N₁ − 1 = expm1(H)`, `H = Σ sᵢ(−ln sᵢ)`, and `−ln sᵢ = ln(T/xᵢ)`: `log1p(rᵢ/xᵢ)` when
  `rᵢ < xᵢ`, which is accurate for a share near 1; `ln T − ln xᵢ` otherwise, where
  `sᵢ ≤ 1/2`, so there is no cancellation and `rᵢ/xᵢ` cannot overflow.

`rᵢ` is the running sum before `xᵢ` in record order plus the running sum after it, added
from the last value back. Both are exact for the values in the vectors and the same in
both languages. C# uses its Kahan-form `LogP1` and `ExpM1`.

## Consequences

- Results can differ from the old ones in the last bits. Every existing vector still passes
  in both languages.
- The generator now works in 700-digit decimal. Three new vectors: `dominant_2_60` and
  `dominant_2_1000` failed in both languages before the change. `subnormal_share`
  (`[1, 2^−1025]`, whose `1/s` overflows) guards the `ln T − ln xᵢ` branch.
- Mutation checks, in each language: `log(1 + r/x)` for `log1p`, or `exp − 1` for `expm1`,
  failed 2 cases; `log1p(r/x)` on both branches failed 1. In Python, `1 − Σ s²` for the
  numerator failed 2. In C#, dropping the after-sum failed 9.
