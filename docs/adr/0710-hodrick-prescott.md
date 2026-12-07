# ADR 0710: Hodrick–Prescott trend

Status: accepted, 2026-12-03. Amended by
[ADR 0731](0731-whittaker-eilers-seminormal.md).

## Context

The Hodrick–Prescott filter splits a series into a smooth trend and a cycle. It is the standard
detrending step for economic and sensor series, and SignalForge had no smoother of this kind:
Savitzky–Golay, the running median and the moving average are all local windows.

The textbook route solves `(I + λD₂ᵀD₂)t = x`, with `D₂` the `(n − 2) × n` second difference.
That matrix's entries grow with `λ`, and its condition number with `λ·n⁴`. At `λ = 10¹²` and
`n = 30`, a dense solve of it was wrong by `10⁻⁴` against the exact rational answer.

## Decision

- **The API.**
  - Python: `hodrick_prescott(samples, smoothing)` in `dsp`, returning the trend.
  - C#: `Dsp.HodrickPrescott(samples, smoothing)`, for real samples.
  - Only the trend is returned. The cycle is `samples − trend`, one subtraction away, and a
    single array keeps both languages' signatures plain.
- **The value.**
  - The trend `t` minimises `Σ (x[i] − t[i])² + λ Σ (t[i] − 2t[i+1] + t[i+2])²`, where `λ` is
    `smoothing`. So `(I + λD₂ᵀD₂)t = x`.
  - With `n < 3`, `λ = 0` or all samples 0, the trend is the samples themselves.
- **The computation.**
  - The samples are scaled by `2^−e`, with `e` the `frexp` exponent of the largest `|x|`. The
    trend is scaled back by `2^e` at the end, so the second differences cannot overflow.
  - By the Woodbury identity, the cycle is `c = D₂ᵀ(I/λ + D₂D₂ᵀ)⁻¹D₂y`, and `t = y − c`.
    `D₂D₂ᵀ` is the pentadiagonal Toeplitz matrix with rows `(1, −4, 6, −4, 1)`.
  - For `λ > 1`, the system solved is `(I/λ + D₂D₂ᵀ)z = D₂y`. For `λ ≤ 1`, it is
    `(I + λD₂D₂ᵀ)z = D₂y`, and `z` is then multiplied by `λ`. Either way the matrix entries stay
    below 7, and no `λ` ever multiplies the samples.
  - The system is solved by a banded `LDLᵀ` factorisation (`L` with two subdiagonals),
    forward substitution, division by `D`, and back substitution, in that order in both
    languages.
- **The rules.**
  - `smoothing` must be finite and `≥ 0`.
  - The samples must be real, finite and non-empty.

## Consequences

- **Accuracy.** Against exact rational solves of the textbook system, at `n = 30`, the error
  stays near `10⁻¹⁴` from `λ = 10⁻³` up to `10¹²`. At `λ = 10⁸` and `n = 30`, a dense solve of the
  textbook system was off by `1.5·10⁻⁸`.
- **Limitation: the error grows with `n` at large `λ`.** The solved matrix `I/λ + D₂D₂ᵀ` has a
  condition number near `min(16λ, n⁴)`, so the absolute error grows like that times the rounding
  unit and the samples' size. Against exact solves (samples of size about 1): `5.5·10⁻¹⁴` at
  `n = 200`, `λ = 1600`; `2.2·10⁻¹⁰` at `n = 200`, `λ = 10⁸`; `2.1·10⁻⁹` at `n = 400`,
  `λ = 10¹²`. The textbook system's condition number is near `16λ` at every `n`, so it is never
  better. A backward-stable least-squares solve of `[I; √λD₂]` was not tried.
- **Linearity.** The trend sums like the samples, and a straight line passes through unchanged,
  because `D₂` removes both. Scaling the samples by a power of 2 scales the trend exactly, except
  where the result is subnormal.
- **Vectors.** The generator builds `I + λD₂ᵀD₂` directly and solves it in exact rational
  arithmetic, independently of the library's cycle form. One case is checked by hand:
  `x = (0, 1, 0)` and `λ = 1` give `t = (2, 3, 2)/7`.
- **Cost.** The factorisation is `O(n)`, as a Python loop in Python.
- **Shared code (ADR 0715).** Since the Whittaker–Eilers smoother, `hodrick_prescott` is that
  smoother at order 2. The general code adds the same terms in the same order, so the trend did
  not change: 300 random cases before and after were the same to the bit.
