# ADR 0711: Prony's method

Status: accepted, 2026-12-03.

## Context

ESPRIT and root-MUSIC give the frequencies of undamped tones, and `exponential_amplitudes` fits
amplitudes at frequencies already known. Nothing fitted damped modes: a ringing filter, a
struck structure, or any signal that is a sum of growing or decaying complex exponentials.
Prony's method fits that model directly, poles and amplitudes, from a short noise-free record.

## Decision

- **The API.**
  - Python: `prony(samples, order)` in `spectral`, returning `PronyModel(poles, amplitudes)`,
    both complex arrays of length `order`.
  - C#: `Spectral.Prony(samples, order)`, overloads for real and complex samples, returning the
    record `PronyModel(Poles, Amplitudes)`.
  - Poles, not frequencies and damping factors: the pole is what the model multiplies by, it
    needs no sample rate, and frequency and damping follow from its angle and magnitude.
- **The value** (conventions: Prony's method).
  - Forward covariance linear prediction over `n = p … N−1`, no windowing; the poles are the
    roots of the prediction polynomial, found as companion-matrix eigenvalues.
  - The amplitudes are the least-squares fit over all `N` samples with those poles.
  - Poles in ascending angle in `(−π, π]`, ties by magnitude. For real samples, a pole within
    `2^−30·|z|` of the real axis is made real first, as ESPRIT and root-MUSIC do, so the sort of
    real poles does not depend on the sign of a rounding error.
- **The computation.**
  - The samples are scaled by a power of 2 first, so the products cannot overflow; poles do not
    change and the amplitudes are scaled back.
  - Both fits use Householder QR, the solver `exponential_amplitudes` already uses in C#
    (`LeastSquares`) and `numpy.linalg.qr` in Python. An exactly 0 diagonal entry of `R` is
    `invalid_argument` in both, so all-zero samples are an error, not a guess.
  - The eigenvalues come from `numpy.linalg.eigvals` in Python and the general complex
    eigensolver ESPRIT uses in C#.
- **The rules.** `order` an integer `≥ 1`; finite samples, at least `2·order`, the fewest for
  which `order` modes determine the prediction.

## Consequences

- **Accuracy.** For an exact sum of `p` distinct modes, both fits are consistent, so the poles
  and amplitudes come back up to rounding times the condition of the prediction and Vandermonde
  systems, which grows as poles crowd together or decay fast.
- **Limitation: noise.** The plain least-squares Prony estimate is biased with noise, and with
  fewer modes than `order` the extra poles are arbitrary (the prediction is rank-deficient).
  Neither language specifies them. A subspace method is the fix: ADR 0712 adds the ESPRIT
  model, which takes its poles from ESPRIT and its amplitudes from this fit.
- **Vectors.** Samples are computed in exact rational arithmetic from chosen poles and
  amplitudes with rational real and imaginary parts, and those poles and amplitudes are the
  expected values. One case is checked by hand: `x = (2, 1, 1/2, 1/4)`, order 1, gives the pole
  `1/2` and the amplitude 2.
- **Cost.** `O(N·p²)` for the fits and `O(p³)` for the eigenvalues.
