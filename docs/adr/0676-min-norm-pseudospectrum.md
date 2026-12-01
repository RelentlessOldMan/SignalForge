# ADR 0676: Minimum-norm pseudospectrum

Status: accepted, 2026-12-01.

## Context

MUSIC (ADR 0664) weights every noise eigenvector equally. Kumaresan and Tufts' minimum-norm
method (1983) uses one vector of the noise subspace instead: the one with first element 1 and the
least norm. Its spurious peaks are weaker than MUSIC's, and it is the usual third member of the
subspace family next to MUSIC and ESPRIT. Every follow-up ADRs 0664 and 0670 listed is built.

## Decision

- `min_norm_pseudospectrum`, C# `Spectral.MinNormPseudospectrum`, with MUSIC's arguments,
  checks, snapshots, scaling and steering vectors (the frequency checks and the steering vector
  are now one helper both functions share, in each language).
- `d = P u₁ / (u₁ᴴ P u₁)`, `P = Σ v_k v_kᴴ` over the noise eigenvectors. `P` does not depend on
  the basis the eigensolver picks for the noise subspace, so neither does `d` (MUSIC's sum has
  the same property; individual vectors do not). The value is `1/|e(f)ᴴ d|²`, `+inf` where
  `e(f)ᴴ d` is 0 or the value overflows.
- `u₁ᴴ P u₁ = Σ |v_k[0]|²` exactly 0 (`u₁` in the signal subspace) is `invalid_argument`.
- Computed as `(first/|e(f)ᴴ w|)²` with `w = P u₁` and `first = u₁ᴴ P u₁`, not through `d`: the
  C# fuzz found records (magnitudes to `2^±500`, zeros) whose `first` is near `1e-311`, where `d`
  is finite but `|e(f)ᴴ d|²` overflows and the value came out 0. The value is at least
  `first/m`, so it cannot overflow that way.

## Consequences

- 24 vectors from the analytic noise projector `I − A(AᴴA)⁻¹Aᴴ` of noise-free tones, as for
  MUSIC (one tone at `m = 2` checked against `1/(4 sin²(π(f − f0)/fs))`), and one
  `invalid_argument` record whose `R` is `diag(1, 0, 0, 0)`.
- `first` within rounding of 0 is not specified: when `u₁` is in the signal subspace up to
  rounding, `first` is rounding noise (a probe with `x₀ = (1, 0, 0, 2^−520)`, true `first`
  `2^−1040`, gave exactly 0 in NumPy), so the value or the error depends on the eigensolver.
- Mutants: the conjugate on `v_k[0]` survives in Python only, because the Python eigenvectors
  come out with a real first row; the C# vectors catch it.
