# ADR 0728: LOESS, the local polynomial's degree

Status: accepted, 2026-12-07.

## Context

LOWESS (ADR 0713) fits a local line. Cleveland and Devlin's LOESS (1988) fits a local quadratic,
which follows peaks and troughs that a line flattens, and a local constant (degree 0) is the
robust tricube-weighted moving average. With ADR 0727's Givens rotations, any degree is the same
solve with more columns.

## Decision

- **The API.** A keyword `degree`, 0, 1 or 2, default 1: Python
  `lowess(samples, span, *, iterations=3, degree=1)`, C#
  `Dsp.Lowess(samples, span, iterations = 3, degree = 1)`. One function, not a second `loess`:
  everything but the columns is shared, and the default keeps every earlier call and vector
  unchanged. Degrees above 2 are rejected: local cubics are rarely used, and with `span`
  samples they fit noise.
- **The fit.** The weighted least-squares polynomial of `degree` in the offset `j − i`, valued at
  `i` (its constant term), from Givens rotations of the rows `√w_j (1, d, d² | x[j])`, then back
  substitution. `m` indices with weight above 0 fix a polynomial of degree `m − 1` at most, so
  the degree used is `min(degree, m − 1)`, and `x[i]` where `m = 0`, as ADR 0727 does for the
  line. So span 3 at degree 2 gives the line where two indices weigh.
- **Everything else** is unchanged: the window, the tricube, the bisquare passes, the early stop
  and the scaling.
- **Degree 1** performs exactly the operations of ADR 0727: 2000 random cases are unchanged to
  the bit.

## Consequences

- **Accuracy.** Against exact rational fits of 600 random cases with outliers: `1.1·10⁻¹⁵` of
  the samples' scale at degree 0, `8·10⁻¹⁵` at degree 2; windows of up to 150 samples at degree
  2, `3·10⁻¹⁵`.
- **A limitation: a weight crossing 0 where few indices weigh.** When a window has at most
  `degree + 1` indices with weight above 0, the fit passes through all of them whatever their
  weights, so a weight changing from 0 to the smallest positive value moves the fit by a finite
  amount. This is the least-squares problem's own discontinuity, in exact arithmetic too, at
  every degree. It shows where a robustness argument `u` is exactly ±1 in exact arithmetic and
  rounds inside: `(0.25, 0.5, −1.5, −2, −1.75, −0.75, −0.75, −0.5)`, span 5, degree 2,
  3 passes, gives `0.25` at index 0 where the exact procedure gives `−0.5`. Data with such exact
  ties are mostly hand-made, and the vectors avoid them. Not fixed: a threshold would move the
  edge, not remove it.
- **Cost** as before, `O((iterations + 1)·N·span)`, about `(degree + 1)²/4` times the line's
  rotations; a million samples at span 101, degree 2 and 3 passes take about 80 s in Python.
- **Vectors.** 12 cases from the exact generator, which solves the local normal equations in
  rationals by Gauss–Jordan, checked against its 2 × 2 form at degree 1; two by hand (degree 0:
  `343/285` at 0 of `(0, 3, 0, 0)`, span 3; degree 2: the parabola through `(−1, 0)`, `(0, 1)`,
  `(1, 0)` gives 1).
