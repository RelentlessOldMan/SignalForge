# ADR 0670: ESPRIT frequencies

Status: accepted, 2026-12-01.

## Context

The MUSIC pseudospectrum (ADR 0664) shows where tones are, but the frequencies still have to be
found by searching a grid. ESPRIT (Roy and Kailath, 1989) gives them directly: the signal
subspace of the snapshot correlation matrix is shift-invariant, and the eigenvalues of the
rotation between its two shifted halves lie at the tones' `z_k`. Two implementations could
differ in which eigenvectors form the subspace, how the rotation is solved, what range the
angle maps to, and how a real eigenvalue of a real record is reported.

## Decision

- `esprit_frequencies(samples, sample_rate, num_signals, order, *, forward_backward=False)`, C#
  `Spectral.EspritFrequencies`, real and complex samples. `R`, the scaling, and the argument
  rules are MUSIC's; the two share their argument checks and the scaled correlation and its
  eigendecomposition in both languages.
- Least squares: `Φ = (E₁ᴴE₁)⁻¹E₁ᴴE₂`. Its eigenvalues do not depend on the basis of the
  subspace, so the eigensolvers' different eigenvector phases do not matter. Python uses
  NumPy's `solve` and `eigvals` (LAPACK). C# solves with partial pivoting and finds the
  eigenvalues of the `p × p` complex matrix with a Householder Hessenberg reduction and
  single-shift QR (Wilkinson shift, an exceptional shift every 11th step).
- The frequencies are `fs·atan2(Im λ, Re λ)/(2π)`, ascending, in `(−fs/2, fs/2]`: `−fs/2`
  is reported as `fs/2`. A real record's Nyquist term gives `λ = −1`, and its sign then fell on
  either side by rounding, so 10 of 300 random records disagreed between the languages.
- For real samples, `Φ` is real apart from the eigenvectors' phases, so its eigenvalues are
  real or come in conjugate pairs. A `λ` whose imaginary part is within `2^-30·|λ|` is taken
  as real. Without this, the eigensolvers' rounding put that `λ` at `−fs/2 + ε` in one language
  and `fs/2` in the other.
- `E₁` of rank below `num_signals` is unspecified (conventions).

## Consequences

- Vectors come from closed forms: for noise-free exponentials `z_k^n` with distinct `ν_k` the
  rows of the steering vectors shift by `z_k`, so the frequencies are exactly `ν_k·fs`. The
  generator also covers damped and growing tones, forward-backward on one snapshot, and samples
  near `2^±1000`. Further cases cover the Nyquist rule: real cosines plus `c·(−1)^n`, chosen
  because each language without the real-axis rule fails some of them, and an angle that
  rounds to exactly `−π`.
- A probe of 300 random noisy records, run in both languages, agrees on all of them; so does
  a grid of 1596 closed-form real records.
- Not built: root-MUSIC, total-least-squares ESPRIT, the eigenvalues for model-order
  selection.
