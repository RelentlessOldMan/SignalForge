# ADR 0664: MUSIC pseudospectrum

Status: accepted, 2026-12-01.

## Context

The spectral module had nonparametric estimators (Welch, multitaper, Lomb-Scargle) and AR
models, but no subspace method. MUSIC (Schmidt, 1986) resolves tones closer than a
periodogram's bin from short records, and it is the usual first subspace estimator. Its parts
that two implementations could define differently are the correlation matrix (which snapshots,
forward-backward or not), the steering vector's normalization and phase origin, and what
happens where the noise subspace is not well defined.

## Decision

- `music_pseudospectrum(samples, sample_rate, frequencies, num_signals, order, *,
  forward_backward=False)`, C# `Spectral.MusicPseudospectrum`, real and complex samples. The
  covariance method: every snapshot of `order` consecutive samples, `R = Σ x_n x_nᴴ`, with
  `J R̄ J` added for forward-backward. The eigenvectors of the `order − num_signals` smallest
  eigenvalues span the noise subspace, and `P(f) = 1 / Σ |e(f)ᴴ v_k|²` with an unnormalized
  steering vector starting at phase 0, its phase reduced to `2π·(c − round(c))` so long
  records keep it accurate. Arguments follow `goertzel` (samples, rate, frequencies).
- `R` is not divided by the number of snapshots, and the eigenvalues are not returned: `P`
  does not depend on either. The samples are divided by a power of 2 first, so `R` cannot
  overflow and `P` does not depend on their scale.
- Python uses NumPy's `eigh` (LAPACK). C# has no dependency, so it gets a cyclic complex
  Jacobi eigensolver: a phase rotation makes each off-diagonal element real, then a real
  Jacobi rotation removes it, until a sweep makes no rotation. Both give the noise subspace to
  rounding when the eigenvalues at the split are apart.
- Ties at the split, `R` of rank below `num_signals`, and values at an exact noise-free tone are
  left unspecified (conventions), since any choice there is the eigensolver's.

## Consequences

- Vectors come from closed forms: for noise-free tones `R`'s range is the span of their steering
  vectors `a_j`, so `P(f) = 1 / (m − bᴴ G⁻¹ b)`, `b_j = a_jᴴ e(f)`, `G` the Gram matrix of the
  `a_j`, computed in the generator with the standard library only. Forward-backward on one
  snapshot of two tones recovers both (the coherent-source case the option exists for).
- Not built: root-MUSIC and ESPRIT frequency estimates, eigenvalues for model-order selection,
  spatial (array) snapshots.
