# ADR 0713: LOWESS

Status: accepted, 2026-12-03. Amended by [ADR 0727](0727-lowess-lone-weight.md): the line
is solved by Givens rotations, and the count of weighing indices picks the fit.

## Context

The smoothers so far (Savitzky–Golay, Whittaker, Hodrick–Prescott, median, Hampel) either fit
one global criterion or use a fixed kernel. Cleveland's LOWESS (1979) fits a weighted line at
each point over its nearest neighbours, then refits with weights that shrink large residuals,
so a few outliers do not bend the curve. Implementations differ in the details: the span as a
fraction rounded to a count, how a tie for the last neighbour is broken, fixed thresholds
(0.001 and 0.999 of the window or of the residual scale) where the weights are taken as 0 or 1,
when a local line is replaced by a mean, and when the robustness passes stop.

## Decision

- **The API.** Python `lowess(samples, span, *, iterations=3)` in `dsp`; C#
  `Dsp.Lowess(samples, span, iterations = 3)`. The samples are uniformly spaced at
  `x = 0, …, N − 1`, as for the other smoothers, so no abscissa is taken.
- **The span is a count**, the number of samples in each window (2 to `N`), not a fraction: a
  fraction would need a rounding rule that two languages can disagree on at the boundary.
- **The value** is in the conventions (LOWESS). Following Cleveland's procedure, the window is
  the `k` nearest indices, a tie for the last one going to the left (as R's `lowess` does on
  uniform data); tricube weights; bisquare robustness weights at six times the median absolute
  residual; `iterations` robustness passes, 3 by default as in R.
- **No fixed thresholds** inside the weights: the tricube and bisquare are used as written. The
  local line falls back to the weighted mean only when `c = 0` exactly, that is when one index
  holds all the weight, not when `c` is small against the data's range as in R.
- **The early stop** is `6s ≤ 2^−36 max |x|`: the fit is then exact up to rounding on at least
  half the samples, and a bisquare scaled to that rounding would weight points by noise. This
  makes exactly linear data come back as the line in both languages.
- **Scale.** The samples are divided by `2^e` (`e` the `frexp` exponent of `max |x|`) before the
  sums and the result multiplied back, so the result scales exactly with the samples.

## Consequences

- **The tie rule changes nothing** on uniform samples: the sample it picks is at distance `h`,
  where the tricube is 0, so going right would give the same fit (a mutation test confirms it).
  It is fixed so the window is defined. The farthest sample of every window has weight 0, so
  `k − 1` samples contribute at most; span 2 returns the samples.
- **The early stop keeps outliers in exact data.** A line with one spike is exact on more than
  half the samples, so the passes stop after the first fit and the spike still bends it, as in
  R's `lowess`; a vector checks this.
- Close to the early-stop threshold the two languages can stop on different passes; the vectors
  stay away from it.
- **Vectors** come from an exact rational evaluation of the same procedure (tricube and
  bisquare weights of rational arguments are rational, and so are the medians and the fits).
- **Cost** `O((iterations + 1)·N·span)`, plus a sort per pass for the median.
