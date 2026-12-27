# ADR 1000: ERB-spaced frequencies stay in order

Status: accepted, 2026-12-26. It amends ADR 0162.

## Context

ADR 0162 promises that `erb_space` is ascending, with its first point exactly `min` and its last
exactly `max`. Each inner point goes from frequency to ERB rate and back, and that round trip is
not exact. A deep review of the units module found that when `min` and `max` are a few steps of
the doubles apart, an inner point can come out below the one before it, or above `max`. The two
languages also gave different points. For example, `erb_space(0.019835196831098273,
0.019835196831098294, 11)` was not ascending, and `erb_space(28139.951487260827,
28139.951487260834, 6)` had an inner point above `max`.

## Decision

After the round trip, each inner point is clamped to at most `max`, and then raised to at least
the point before it. Python does this with `np.minimum` and `np.maximum.accumulate`. C# does it
with `Math.Min` and `Math.Max` in its loop. Where the points were already in order and inside
`[min, max]`, which covers any range wider than a few steps of the doubles, they are unchanged
bit for bit. Where they were not, each changed point moves only to a neighbour that was already
inside the range.

## Consequences

- Points are non-decreasing, and lie in `[min, max]`, for every input. They can repeat when
  there are more points than doubles in the range.
- New tests in both languages: three close-ends cases and 2000 random ranges of one to eight
  steps. There is one new vector, `erb_space.close_ends`, whose tolerance is `max − min`.
- Mutants 7 of 7.
