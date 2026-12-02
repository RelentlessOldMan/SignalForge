# ADR 0686: Burg's fit and AR order selection at a power-of-2 scale

Status: accepted, 2026-12-02. Amends [ADR 0205](0205-burg-fit.md) and
[ADR 0206](0206-ar-order-selection.md).

## Context

After ADR 0685, a probe called every vector case with its samples rescaled so that the largest
is near `2^1023`, then near `2^−1000`, and compared the result with the unscaled one for the
measures that do not depend on scale. `burg` and `ar_order_selection` raised on valid records in
both languages:

- At `2^1023` the squares overflow, so the error energy is `+∞` and a reflection coefficient
  comes out NaN: "a reflection coefficient has |k| ≥ 1".
- At `2^−1000` the squares underflow to 0: "the prediction errors vanish".

The reflection coefficients and the filter are ratios and do not depend on scale. `burg_psd`
already scaled its samples first (ADR 0682), but `burg` itself did not.

## Decision

- **`burg`** runs the recursion on the samples times `2^−e`, with `e` the exponent of the largest
  real or imaginary part (the same exact scaling as `burg_psd`'s). It multiplies the error by
  `2^(2e)` at the end. When the samples' squares stay in the doubles, every result is bit for bit
  the same as before. Past them, the error is `+∞` or 0, and in C# subnormal where it is subnormal.
- **`ar_order_selection`** computes its errors and FPE at the same scale and multiplies them by
  `2^(2e)`. It picks the FPE order from the scaled values, which have the same order as the true
  ones. The AIC is `N ln σ² + 2p` where `σ²` is a normal double, as before. Elsewhere it is
  `N (ln(σ² 2^(−2e)) + 2e ln 2) + 2p`, finite, so the AIC order is still right.
- C# reuses `Spectral.UnitScaled`, now internal.

## Consequences

- Tests in both languages:
  - an AR(1) record, real and complex, at `2^1000` and `2^−900` gives the unit-scale filter and
    reflections exactly;
  - an AR(2) record at `2^1000`, `2^−900` and `2^−520` (subnormal errors) gives the same orders,
    with the errors and FPE exactly scaled;
  - at `2^300` the AIC is exactly `N ln σ² + 2p`.
- The new tests failed on the old code: 6 in Python, 7 in C#.
- Mutants caught in each language: no scaling in either function, no scale back, the plain log
  everywhere or the split log everywhere, a threshold of `> 0` instead of normal, and the FPE
  order taken from the scaled-back (infinite) values.
- Four vectors from the hand fractions of `x = [1, 2, 3]`, scaled.
