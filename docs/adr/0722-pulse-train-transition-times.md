# ADR 0722: Rise and fall times of each edge of a pulse train

Status: accepted, 2026-12-03.

## Context

Pulse train metrics (ADR 0718) time each edge at its mid-level crossing only. A clock's or a
PWM output's rise and fall times vary from edge to edge, and IEEE 181 measures the transition
duration of each edge. `pulse_metrics` on a slice gives them for one pulse, but the caller has to
find the slices.

## Decision

- **The API.** `PulseTrainMetrics` gains two fields at the end: `rise_times` (C#
  `RiseTimes`), one per rising edge in the order of `rising_edges`, and `fall_times` (C#
  `FallTimes`), one per falling edge. Arguments are unchanged. In C# the record's constructor
  gains the two parameters, a breaking change to code that constructs the record itself; no
  caller in the repo does.
- **The value.**
  - A rise starts at the last upward crossing of `low` (`s[n−1] < low ≤ s[n]`) before the
    sample that ends the edge, and ends at that edge's crossing of `high`, both interpolated
    between samples as the mid crossings are: `n − 1 + (level − s[n−1])/(s[n] − s[n−1])`.
  - A fall starts at the last downward crossing of `high` (`s[n−1] ≥ high > s[n]`) and ends at
    the crossing of `low` by the sample that ends the edge.
  - The time is the difference in samples, divided by the rate once.
  - These are the hysteresis rules of ADR 0718 applied to the far levels: a dip back below `low`
    during a rise restarts it, and a rebound that stays below `high` during a fall does not.
- **An edge already under way.** If the record starts between `low` and `high` and the first edge
  has no crossing of its start level, its time is NaN. A first sample exactly on `low` counts as
  not below it (ADR 0718), so the rise left the low region at or before the first sample: NaN. A
  first sample exactly on `high` has reached it, so the fall starts there and has a time. After
  the first edge every edge has a start crossing: a rise begins below `low`, where the last fall
  ended, and a fall begins at or above `high`, where the last rise ended.

## Consequences

- **Order.** `low` crossing ≤ mid crossing ≤ `high` crossing for each rise, and the reverse for
  each fall, so each time is above 0 and the mid-level edge lies within it.
- **Runts** still give no edge and so no time.
- **Linearity.** As for the edges: offsets and mirror images give the same times.
- **Means.** No mean rise or fall time is returned; the arrays may hold a NaN first entry, which
  a caller can skip.
- **Vectors.** The generator computes each time in exact rationals in the samples' own units,
  with the levels as the doubles they are. Every existing case gains the two fields, and six
  cases are added: a dip below `low`, records starting mid-fall, mid-rise, exactly on `low` and
  exactly on `high`, and a sample on `low` partway up. One case is checked by hand: ADR 0718's
  square wave gives rise and fall times of `0.9 − 0.1` as doubles, `4/5` to `10⁻¹⁶`.
- **Not built.** Separate thresholds for rising and falling edges; overshoot and settling of
  each edge.
