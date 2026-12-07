# ADR 0729: LOWESS fits beyond the doubles

Status: accepted, 2026-12-07. Amended by
[ADR 0732](0732-lowess-at-the-largest-double.md).

## Context

LOWESS (ADRs 0713, 0727, 0728) computes at a `2^−e` scale and scales back at the end. A local
line or quadratic extrapolates, so near the ends of a window the fit can pass the largest
sample: `(M, M, −M, 10^308)`, `M` the largest double, span 4, no pass, has the exact fit
`1.2395 M` at 0. Scaling back then overflowed: Python returned infinity with NumPy's overflow
warning, C# returned infinity silently. Found by the review of ADRs 0724–0727; 14 of 1500
random cases near the largest double did this.

## Decision

Where any value of the fit scaled back is not finite, both languages raise
`invalid_argument` ("the fit exceeds the largest double"; C# names `samples`), as the
Whittaker–Eilers trend does (ADRs 0723, 0725). (ADR 0732, from the review of ADRs 0728–0730:
a degree 0 fit is a weighted mean of samples, but its rounding can still pass the largest
double, as at constant data `M`; ADR 0732 returns `±M` there.)

## Consequences

- The fit at a point within rounding of the largest double may be returned in one language and
  raise in the other: the two round differently in the last bits. (Since ADR 0730 the two agree
  to the bit, and on every near-`M` case the review of ADRs 0728–0730 tried, raise together.)
- Tests in both languages bracket the edge from the exact generator: the samples times 0.8
  give `0.9916 M`, times 0.81 give `1.004 M` and raise. One vector of each.
