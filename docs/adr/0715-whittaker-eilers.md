# ADR 0715: Whittaker–Eilers smoother

Status: accepted, 2026-12-03. Amended by
[ADR 0731](0731-whittaker-eilers-seminormal.md) and
[ADR 0739](0739-whittaker-eilers-order-ten.md), which lifts the trend's limit to order 10.

## Context

The Hodrick–Prescott trend (ADR 0710) penalises second differences. Whittaker's smoother, as
Eilers made it popular, is the same idea for any order of difference: order 1 gives a smoothed
step, order 3 keeps quadratics. Spectroscopy and sensor work use orders 1 to 4. ADR 0710's code
was written for order 2 only.

## Decision

- **The API.**
  - Python: `whittaker_eilers(samples, smoothing, *, order=2)` in `dsp`, returning the trend.
  - C#: `Dsp.WhittakerEilers(samples, smoothing, order = 2)`, for real samples.
  - The default order 2 is the Hodrick–Prescott trend.
- **The value.**
  - The trend `t` minimises `Σ (x[i] − t[i])² + λ Σ ((D_d t)[i])²`, where `λ` is `smoothing` and
    `D_d` is the `(n − d) × n` difference of order `d`, with rows `(−1)^(d−j) C(d, j)`. So
    `(I + λD_dᵀD_d)t = x`.
  - With `n ≤ d`, `λ = 0` or all samples 0, the trend is the samples themselves.
- **The computation.** ADR 0710's method with `D_d` for `D₂`:
  - The samples are scaled by `2^−e`, `e` the `frexp` exponent of the largest `|x|`.
  - The cycle is `D_dᵀz`, with `(I/λ + D_dD_dᵀ)z = D_dy` for `λ > 1`, or `(I + λD_dD_dᵀ)z = D_dy`
    and then `λz` for `λ ≤ 1`.
  - `D_dD_dᵀ` is banded Toeplitz with entries `(−1)^k C(2d, d + k)`, `k = 0, …, d`; it is
    factored by a banded `LDLᵀ` with `d` subdiagonals.
  - Every sum runs from the nearest term outwards, as ADR 0710's did, so at order 2 the result
    is the Hodrick–Prescott trend to the bit. `hodrick_prescott` now calls this code.
- **The rules.**
  - `order` must be an integer from 1 to 6.
  - `smoothing` must be finite and `≥ 0`.
  - The samples must be real, finite and non-empty.

## Consequences

- **Accuracy.** Against exact rational solves at `n = 120`, samples of size about 1:

  | order | `λ = 1` | `λ = 10³` | `λ = 10⁸` |
  |---|---|---|---|
  | 1 | `2·10⁻¹⁶` | `3·10⁻¹⁵` | `4·10⁻¹⁵` |
  | 3 | `7·10⁻¹⁶` | `2·10⁻¹³` | `3·10⁻⁹` |
  | 4 | `9·10⁻¹⁶` | `7·10⁻¹³` | `1·10⁻⁸` |
  | 6 | `9·10⁻¹⁵` | `3·10⁻¹²` | `4·10⁻⁸` |

- **Limitation: orders above 6 are refused.** The band entries and the condition number grow
  like `4^d`. At `n = 40`, order 8 and `λ = 10⁸` the trend was off by `4·10⁻⁶`, order 12 by
  `2·10⁻³`, order 28 by `2·10⁻⁵` even at `λ = 10⁻³`. The cap keeps the error within about
  `10⁻⁷` of the samples' size for `λ ≤ 10⁸` at these lengths; like ADR 0710's, the error still
  grows with `n` at large `λ`.
- **Polynomials.** A polynomial of degree below `d` has no `d`-th difference, so integer-valued
  ones pass through unchanged, and the cycle is orthogonal to `1, k, …, k^(d−1)`.
- **Vectors.** The generator builds `I + λD_dᵀD_d` from the binomial rows and solves it in exact
  rational arithmetic, independently of the library's cycle form. One case is checked by hand:
  `x = (0, 1)`, `d = 1`, `λ = 1` give `t = (1/3, 2/3)`. The order-6 case is held to `10⁻¹⁰`.
- **Cost.** `O(n·d²)`, as a Python loop in Python.
- **Weights (ADR 0720).** Weights and gaps are built later, by a direct solve of
  `(W + λD_dᵀD_d)t = Wx`, since ADR 0721 by least-squares QR; the unweighted trend did not
  change.
