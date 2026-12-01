# ADR 0680: Covariance-method AR PSD

Status: accepted, 2026-12-01. It is the third parametric estimator, after Yule-Walker (ADR 0203)
and Burg (ADR 0204), with their result shape.

## Context

Yule-Walker fits the autocorrelation of the zero-padded record, and Burg fits one reflection
coefficient at a time. The covariance method and Marple's modified covariance method fit all `p`
coefficients at once, by least squares over the prediction errors that use only samples inside
the record. Without the implied window, short records keep sharper peaks. The modified form also
has less frequency bias and line splitting than the plain covariance method.

## Decision

- **The API.**
  - Python: `covariance_method_psd(samples, sample_rate, order, *, modified=False, nfft=None,
    one_sided=None)` in `spectral`.
  - C#: `Spectral.CovarianceMethodPsd`, with a real overload (`oneSided = true`) and a `Complex`
    overload (two-sided).
  - Both return a `SpectralDensity`, with the fields of ADR 0203.
  - `modified` is a flag rather than a second function: the two forms differ only by the backward
    rows.
- **The fit.**
  - Forward equations `Σ_{j≥1} a_j x_(n−j) = −x_n` for `n = p … N−1`.
  - With `modified`, also backward equations `Σ_{j≥1} a_j x*_(n−p+j) = −x*_(n−p)` for the same
    `n`. That is the backward predictor with the conjugate coefficients, as for a stationary
    process.
  - They are solved in least squares by Householder QR: `numpy.linalg.qr` and a triangular solve in
    Python, and the same reflections written out in C#. That one QR is shared with the exponential
    amplitudes (ADR 0679).
  - `σ²` is the energy of the residuals, computed from the equations rather than from `Qᴴb`,
    divided by the number of equations.
- **Scaling.** The samples are divided by `2^e`, `e` the exponent of their largest real or
  imaginary part. That keeps the error energy from overflowing for samples near `1e200` or
  underflowing for subnormal ones. `σ²/(fs·|A|²)` is multiplied back by `4^e`.
- **The rules.**
  - `order ≥ 1`, and there are more equations than `order`: `N > 2p`, or `2(N − p) > p` with
    `modified`. With exactly `order` equations the fit is exact, and `σ²` would be a rounding
    residue.
  - `nfft ≥ order + 1`, defaulting to `N`.
  - These are `invalid_argument`:
    - all-zero samples;
    - a zero error energy;
    - an exactly zero diagonal entry of `R`, which an all-zero column gives;
    - an `A` that is exactly zero on a bin.
  - Unlike Burg's, the fitted filter is not guaranteed minimum phase.

## Consequences

- **Vectors.** Their expected values come from a stdlib solve of the normal equations
  `(YᴴY) a = −Yᴴy` by complex Cholesky, with `|A|²` evaluated with `cmath`.
  - `x = [1, 2, 3]` with `p = 1` gives `a₁ = −8/5` and `σ² = 1/10`.
  - The modified form gives `a₁ = −8/9` and `σ² = 17/18`. That `a₁` is Burg's `k₁` for the same
    record, as it must be at order 1.
- **Records the model fits to rounding** (noiseless tones at the right order) are not specified:
  their error energy is a rounding residue that the two languages compute differently.
