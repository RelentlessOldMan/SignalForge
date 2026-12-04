# ADR 0725: Whittaker–Eilers and Hodrick–Prescott trends beyond the doubles

Status: accepted, 2026-12-03. Extends [ADR 0723](0723-whittaker-eilers-weights-review.md)'s
check to the unweighted form.

## Context

ADR 0723 made a weighted trend past the largest double raise, and left the unweighted form
(ADRs 0710, 0715) unchecked. It has the same fault: the trend is solved at the samples' scale
near 1 and scaled back by `2^e`, and a smoothed trend can extrapolate past every sample. At
`λ = 10³⁰⁰` the order-2 trend of `(0, 0, a, a)` is its least-squares line, `−a/10 + 2ak/5`,
which is `1.1a` at `k = 3`: for `a = 1.7·10³⁰⁸` Python returned infinity with a NumPy overflow
warning (an exception where warnings are errors), and C# returned infinity silently.
`hodrick_prescott` is the order-2 form and did the same.

## Decision

- The unweighted form raises `ValueError` (C#: `ArgumentException` naming `samples`) when any
  trend value is not finite, with the same message as the weighted form, "the trend exceeds the
  largest double". The check is after the scale back, so a trend just below the largest double
  is returned.
- Values are unchanged to the bit wherever the trend is finite.

## Consequences

- **Tests.** Both languages check `hodrick_prescott` on `(0, 0, a, a)` at `λ = 10³⁰⁰`, returned
  for `a = 1.6·10³⁰⁸` and raising for `1.7·10³⁰⁸`, and the order-3 Whittaker–Eilers trend of
  `(0, 0, 0, a, a)`, the least-squares quadratic `(a/35)(−2, 1, 9, 22, 40)`, scaled to end 5%
  below and 5% above the largest double. All four failed before.
- **Vectors.** Two error cases, `hodrick_prescott.trend_too_large` and
  `whittaker_eilers.unweighted_trend_too_large`, from the line by hand.
