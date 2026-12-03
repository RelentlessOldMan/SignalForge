# ADR 0714: Step response

Status: accepted, 2026-12-03.

## Context

A step response is judged by how fast it rises, how far it overshoots and how long it takes to
settle. Tools differ on the reference values (the first and last samples, or levels found from a
histogram of the two states), on whether times are taken at samples or interpolated between
them, on which crossing of a level counts when the response rings, and on how "settled" is
decided. SignalForge had no such measurement.

## Decision

- **The API.** Python `step_response(samples, sample_rate, *, initial=None, final=None,
  settling_band=0.02, rise_low=0.1, rise_high=0.9)` in `measurements`, returning the dataclass
  `StepResponse(rise_time, settling_time, overshoot, undershoot, peak, peak_time)`; C#
  `Measurements.StepResponse(samples, sampleRate, initial, final, settlingBand, riseLow,
  riseHigh)` returning a record with the same fields.
- **Reference values** are given or taken as the first and last samples: no histogram of the
  states, whose bin count would be one more choice for the two languages to agree on. A caller
  who knows the levels passes them.
- **Times are interpolated** on the straight line between samples, so they are not limited to
  the sample grid.
- **Rise time uses the first time each level is reached**, so a response that rings and crosses
  a level again does not change it. A step that goes down is handled by the sign of `A`: `s` is
  always the fraction of the way from `y₀` to `y_f`.
- **Settling** is the last time the response enters the band and stays in it to the end of the
  record; a record that ends outside the band has not settled (NaN). The band is a fraction of
  the step, 2 % by default.
- **Overshoot and undershoot are fractions** of the step, not percent, like the other ratios in
  SignalForge. Undershoot is the excursion past `y₀` away from `y_f`.
- **Events that do not happen are NaN**, as for gain compression, not errors: a slow response
  whose record ends before the 90 % level is a result, not a bad argument.

## Consequences

- The defaults make `final` the last sample, so the last sample is always in the band and
  `settling_time` is NaN only when `final` is given.
- Comparisons with the band are on computed `s`, so a sample within rounding of the band's edge
  can fall on either side; the vectors keep away from the edges.
- **No scaling to a power of 2.** Scaling every value by the largest flushed a tiny step to 0
  beside a huge sample (`[1e-320, 1e300, 2e-320]` divided by zero), and plain differences are
  never less accurate. Only when a difference overflows are the values halved first. Fractions
  of the step that are not doubles (beyond `1.8e308`) are refused, since the interpolations
  would turn them into NaN: found in review, the day it was built.
- **Segments wider than a double.** Two fractions can each be doubles while the segment between
  them is not (`2^1023` to `−2^1023`). Its interpolation then divided by infinity and put every
  crossing at the segment's start. Now the fraction along a segment is taken from halves when
  the span overflows. Found in ADR 0716's re-review; pulse metrics share the code.
- **Vectors** are exact: every value is a rational function of the samples.
- **Cost** `O(N)`.
