# ADR 0718: Pulse train metrics

Status: accepted, 2026-12-03.

## Context

Pulse metrics (ADR 0716) measure the first pulse of a record. A clock, a PWM output or a
keyed carrier's envelope is a train of pulses, measured by its edges, period, width and duty
cycle (IEEE 181's pulse train measurements). Noise near the mid level makes a plain mid-level
crossing count chatter, so the edges need hysteresis.

## Decision

- **The API.**
  - Python: `pulse_train_metrics(samples, sample_rate, *, base_level=None, top_level=None,
    low=0.1, mid=0.5, high=0.9)` in `measurements`, returning
    `PulseTrainMetrics(rising_edges, falling_edges, period, width, duty_cycle)`.
  - C#: `Measurements.PulseTrainMetrics(samples, sampleRate, baseLevel, topLevel, low, mid,
    high)`, returning the record `PulseTrainMetrics`.
  - `pulse_train` is taken by the rectangular pulse generator in `waveforms`, so the
    measurement is `pulse_train_metrics`, after `pulse_metrics`.
- **The levels.**
  - A level not given is the state level (ADR 0717) at its default 100 bins: `low` for the
    base, `high` for the top. A train has many samples on each state, so the histogram mode
    fits it better than one sample, as pulse metrics use.
  - `s[n]` is the step response's fraction of the pulse, by the shared code.
- **The edges, with hysteresis.**
  - The record starts in the high state if `s[0] ≥ mid`, else in the low state.
  - In the low state, a rising edge ends at the first sample at or above `high`. It is timed at
    the last upward crossing of `mid` before that sample, interpolated between samples. The
    state turns high.
  - In the high state, a falling edge ends at the first sample below `low`, timed at the last
    downward crossing of `mid`. The state turns low.
  - A sample exactly on `mid` counts as above it, and one exactly on `high` has reached it; one
    exactly on `low` has not fallen below it. These match pulse metrics.
  - Crossings that turn back before the far level are chatter, not edges. A pulse that never
    reaches `high` (a runt) gives no edges.
  - A crossing always exists before an edge ends: reaching `high` from the low state means
    crossing `mid` upwards, and falling below `low` from the high state means crossing it
    downwards.
- **The metrics.**
  - `period` is `(last − first rising edge)/(count − 1)`, the mean spacing of the rising edges.
    It is NaN with fewer than 2.
  - `width` is the mean time from a rising edge to the next falling edge, summed in order. A
    record that starts high has its first falling edge before any rising edge, so rising edge
    `i` pairs with falling edge `i + 1`. A rising edge with no falling edge after it is not
    counted. It is NaN with no pairs.
  - `duty_cycle` is `width/period`, NaN if either is.
- **The rules.** As pulse metrics: samples real, finite, at least 2; finite `sample_rate > 0`;
  finite levels when given; `top ≠ base`; `0 < low < mid < high ≤ 1`. A defaulted level also
  needs samples not all equal.

## Consequences

- **Not built.**
  - Periods from falling edges, or per-cycle periods and widths as arrays (the edges are
    returned, so a caller can take differences).
  - Separate thresholds for rising and falling edges.
- **Mid-level timing.** Each edge is timed at the mid level only. Rise and fall times of each
  edge of a train are not measured. `pulse_metrics` on a slice gives them for one pulse.
- **Linearity.** As for pulse metrics: offsets and mirror images give the same times.
- **Vectors.** The generator works in exact rationals in the samples' own units, as for pulse
  metrics. It refuses a sample within `10⁻⁹` of a reference level or a bin edge, and keeps a
  sample exactly on a level only if its fraction of the pulse is exact in doubles. Defaulted
  levels are the exact state levels, rounded to doubles. One case is checked by hand: a square
  wave `(0, 0, 1, 1, 0, 0, 1, 1, 0, 0)` at 1 Hz gives rising edges 1.5 and 5.5, falling edges
  3.5 and 7.5, period 4, width 2 and duty cycle 1/2.
- **Cost** `O(N)`, plus the state levels' `O(N + bins)` when a level defaults.
