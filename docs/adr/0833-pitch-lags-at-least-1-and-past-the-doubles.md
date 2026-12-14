# ADR 0833: Pitch lags at least 1, and past the doubles

Status: accepted, 2026-12-14. It amends ADRs 0150 and 0152, from the review of ADRs 0141 to 0160.

## Context

`autocorrelation_pitch` and `cepstrum_pitch` search the whole lags `ceil(fs/max)` to
`floor(fs/min)`. Two edges failed:

- **Lag 0.** When `fs/max` is 0, as with `fs = 1e-300` and `max = 1e300`, the range could be
  just lag 0. Python divided `fs` by 0 (`ZeroDivisionError`); C# read the neighbour at lag −1
  (`IndexOutOfRangeException`).
- **A lag past the doubles.** When `fs/min` is infinite, as with `min = 1e-320`, Python's
  `floor` raised `OverflowError`. C# kept the infinity, and its callers rejected it already.

Neither is a bad-argument error, so neither matched `invalid_argument`.

## Decision

- Every lag is at least 1: `lo = max(1, ceil(fs/max))`, in both languages. A range with no whole
  lag of at least 1 is the existing "no whole lag" error.
- Python caps `fs/max` and `fs/min` at `2^62` before taking whole numbers. No sample array
  reaches that length, so the callers' "lag longer than the samples allow" errors reject it. C#
  keeps the infinity, which those same checks already reject.

## Consequences

- Two vectors per measure: `lag_past_the_doubles` and `lag_below_1`, both `invalid_argument`.
- Three cases per measure in each language's tests.
