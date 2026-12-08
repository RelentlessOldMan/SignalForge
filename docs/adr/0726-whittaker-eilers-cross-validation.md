# ADR 0726: Whittaker–Eilers leave-one-out cross-validation

Status: accepted, 2026-12-03. Its computation, from `1 − h`, is superseded by
[ADR 0754](0754-whittaker-eilers-cv-unweighted-direct.md); the score is unchanged.

## Context

The Whittaker–Eilers smoother (ADR 0715) takes its smoothing `λ` from the caller. Eilers (2003)
chooses it by leave-one-out cross-validation: each sample is predicted by the smoother of the
others, and the `λ` with the smallest root mean square error is chosen. Refitting `n` times
costs `O(n²)`. For a linear smoother `t = Hx` the leave-one-out error is `(x[i] − t[i])/(1 − h_ii)`,
so one fit and the diagonal of `H = (I + λD_dᵀD_d)⁻¹` are enough.

## Decision

- **The API.** Python `whittaker_eilers_cv(samples, smoothing, *, order=2)` in `dsp`, C#
  `Dsp.WhittakerEilersCv(samples, smoothing, order = 2)`, returning the score
  `√(mean(e²))`, `e[i] = (x[i] − t[i])/(1 − h_ii)`, in the samples' units. The caller scans `λ`
  and takes the smallest score: a scan's range and spacing are the caller's choice, and the
  score can have more than one local minimum.
- **The computation.**
  - As in ADR 0715: the samples scaled by `2^−e`, `A = I/λ + D_dD_dᵀ` for `λ > 1` or
    `I + λD_dD_dᵀ` for `λ ≤ 1`, factored by the same banded `LDLᵀ`, now split into a factor
    and a solve (unchanged to the bit), and `z = A⁻¹D_dy`.
  - The cycle `x − t` is `c·D_dᵀz` and `1 − h_ii` is `c·(D_dᵀA⁻¹D_d)_ii`, with `c = 1` or `λ`,
    so `c` cancels: `e[i] = (D_dᵀz)_i / (D_dᵀZD_d)_ii`, `Z = A⁻¹`. Computing `1 − h_ii` itself,
    not by subtracting `h_ii` from 1, keeps its digits where `h_ii` is near 1 (small `λ`), and
    no `λ` multiplies either term, so small `λ` cannot underflow them.
  - `Z` is needed only within the band, `|p − q| ≤ d`. It comes from the factors by Takahashi's
    recurrence, `Z = D⁻¹L⁻¹ + (I − Lᵀ)Z`, from the last row up: `O(n·d²)`, as the fit.
  - The mean square is taken of `e/max|e|` and scaled back, so it neither overflows nor
    underflows; a score past the largest double raises.
- **The rules.**
  - `order` an integer from 1 to 6; samples real and finite.
  - `smoothing` finite and above 0: at `λ = 0` the trend is the samples, `h_ii = 1`, and a sample
    left out has no prediction.
  - More samples than `order`: otherwise there is no difference to smooth and again `h_ii = 1`.
  - All samples 0 give 0.
- **Not weighted.** With weights the score needs the diagonal of the weighted hat matrix
  `(W + λD_dᵀD_d)⁻¹W`, over the samples with a weight above 0, which ADR 0721's QR solve does not
  give as it stands. Amended by [ADR 0746](0746-whittaker-eilers-weighted-cv.md): built, from the
  QR's `R`.

## Consequences

- **Accuracy.** Against exact leave-one-out refits at `n = 30`, with `λ` from `10⁻⁸` to `10¹²`:
  within `10⁻¹⁴` relative up to `λ = 1` at every order; at larger `λ`, `2·10⁻¹⁴` (order 2),
  `10⁻¹²` (orders 3 and 4), `3·10⁻¹¹` (order 5) and `7·10⁻¹⁰` (order 6), following the
  conditioning of `A` as ADR 0715's trend does. These are not general bounds: the error grows
  with `n` at high order and large `λ`, as the trend's does. At `n = 120` and `λ = 10¹²`, against
  a 90-digit reference (review of 2026-12-07): `8·10⁻¹³` (order 2), `1.5·10⁻⁶` (order 4) and
  `1.5·10⁻³` (order 6), where the trend itself is off by `3·10⁻³`; at order 6 and `λ = 10⁶`,
  `2·10⁻¹⁰`.
- **Scaling.** The score scales exactly with the samples by a power of 2.
- **Vectors.** The generator solves each of the `n` refits directly, as the trend with weight 0
  at the sample left out, in exact rationals, and takes the square root in 50-digit decimals: the
  definition, independent of the hat-matrix route. Two cases by hand: `(0, 1)`, order 1, `λ = 1`
  scores 1; `(0, 3, 0)` scores `√(17/3)`, from the refits `(0, 0, 0)` and `(2, 2, 1)`.
- **Cost.** One banded factorisation and `O(n·d²)` more; a million samples at order 3 in well
  under a second in C#.
