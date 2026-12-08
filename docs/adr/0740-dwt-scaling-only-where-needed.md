# ADR 0740: The DWT scales only where a sum could leave the doubles

Status: accepted, 2026-12-07. Amends [ADR 0736](0736-discrete-wavelet-transform.md).

## Context

ADR 0736 scales the inputs of `dwt` and `idwt` by `2^−e`, `e` the binary exponent of the largest
magnitude, and the outputs by `2^e`. The review of ADR 0736 found that this loses whole
coefficients far above the subnormals when one sample is large: a sample below about
`max|x|·2^−1022` becomes subnormal or 0 after the scaling, even where its own coefficient never
meets the large sample. Against `decimal` sums at 40 digits:

- `dwt([1e308, 1e308, 1e-300, 1e-300], "haar")` gave `a_1 = 0` for `1.41·10⁻³⁰⁰`;
- `dwt([1e300, 0, 1e-20, 3e-20], "haar")` gave `a_1` off by `4.6·10⁻⁵` relative;
- `idwt([1e308, 1e-300], [0, 2e-300], "haar")` gave 0 for the last two samples.

Plain double sums get each of these to an ulp.

## Decision

- The scale is `2^−s` with `s = min(e, 0) + max(e − 1022, 0)`, the same in both languages:
  - below 1 (`e < 0`), up to a largest magnitude in `[1, 2)`, which is exact, so subnormal
    inputs are summed with full precision and each result is rounded once;
  - from `2^1023` (`e = 1023`), down by 1, so every partial sum fits: a partial sum is at most
    `Σ|h_j|` times the largest magnitude, forward and inverse (in the inverse a Daubechies 2
    sample takes `h_j a_k + g_j d_k` for `j` and `j + 2`, whose four `|h|` and `|g|` are the
    four taps once), and `Σ|h_j|` is `√2` for Haar and `1.673` for Daubechies 2;
  - otherwise not at all.
- A power of 2 still scales the result exactly, but where a product or partial sum falls below
  the normal doubles.

## Consequences

- With the largest magnitude at `2^1023` or above, digits below `2^−1073` are lost, not
  `2^−1074`. A threshold of 1021 instead of 1022 loses one more binary order there and is not
  told apart by any test (an equivalent mutant).
- Vectors: `haar_wide_range`, `db2_wide_range` and `haar_inverse_wide_range` (the review's cases,
  `abs` tolerance 0) fail under the old scaling; `db2_tiny`'s tolerance is now exact, which
  fails without the scale-up; `db2_partial_overflow` and `db2_inverse_overflow` fail without
  the scale-down.
