# ADR 0712: ESPRIT model of damped exponentials

Status: accepted, 2026-12-03.

## Context

Prony's method (ADR 0711) fits poles and amplitudes, but its linear prediction is biased with
noise, and with fewer modes than its order the extra poles are arbitrary. ESPRIT (ADR 0670)
already finds the signal subspace of the snapshot correlation matrix and the rotation `Φ`
between its shifted halves. The rows of that matrix are indexed by the power of the pole, so
the eigenvalues of `Φ` are the poles themselves, damped or not, and `esprit_frequencies`
keeps only their angles.

## Decision

- **The API.**
  - Python: `esprit_model(samples, num_signals, order, *, total_least_squares=False)` in
    `spectral`, returning the `PronyModel` of ADR 0711.
  - C#: `Spectral.EspritModel(samples, numSignals, order, totalLeastSquares = false)`, for real
    and complex samples.
  - No sample rate: poles need none. No forward-backward averaging: it adds the mirrored
    poles `1/conj(z)`, which equal `z` only for undamped tones.
- **The value** (conventions: ESPRIT model).
  - The poles are ESPRIT's `λ_k`, computed by the same code as `esprit_frequencies` (the
    computation is shared, not copied), with the same real-axis rule for real samples.
  - The order and the amplitudes are Prony's, by the same code as `prony`.
- **The rules.** ESPRIT's, less the sample rate.

## Consequences

- **Noise.** The subspace step averages over the snapshots, so the poles are far less biased
  than Prony's with noise; the tests check this on noisy damped modes. In exact arithmetic the
  subspace is that of the Hankel-matrix SVD of the matrix-pencil and HTLS methods, but here it
  comes from the eigenvectors of the correlation matrix, so it loses about half the digits on
  ill-conditioned data, as ESPRIT does.
- **Vectors.** As for Prony: samples computed exactly from chosen poles and amplitudes, which
  are the expected values. The noise-robustness is a statistical test in each language, since
  random streams differ between them.
- **Cost.** ESPRIT's `O(N·m + m³)` and Prony's `O(N·p²)` amplitude fit.
