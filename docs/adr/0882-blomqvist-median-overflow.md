# ADR 0882: Blomqvist's beta halves the middle values when their sum overflows

Status: accepted, 2026-12-15.

## Context

Blomqvist's beta (ADR 0375) takes each variable's median as `(a + b)/2` of the two middle values
for an even count. With values near the largest double that sum overflows: four values from
1.5e308 to 1.75e308 had an infinite median, every sample fell below it, and beta came back 0
where it is 1. Found by a search of the source for midpoint sums, after ADR 0881.

## Decision

- The median is formed as before. Only when it is not finite, it is formed again as
  `a/2 + b/2`, exact there. The halves are not used otherwise: for subnormal middle values they
  differ from `(a + b)/2` (two copies of the least subnormal would give 0, not that value).
- `x − median` past the doubles is infinite with the right sign, which is all the sign test uses.
- C#'s shared median helper keeps its bits; Blomqvist's beta has its own. The biweight
  midcorrelation, the other user, already recovers from an infinite median.

## Consequences

- Beta no longer depends on the records' level. Every record whose median was finite keeps its
  old result.
