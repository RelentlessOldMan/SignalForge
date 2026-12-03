# ADR 0716: Pulse metrics

Status: accepted, 2026-12-03.

## Context

Step-response metrics (ADR 0714) time one transition. A pulse has two: a leading edge away from
the base level and a trailing edge back to it. Its rise time, fall time and width (between the
mid-level crossings) are the standard measurements of IEEE 181, on oscilloscopes and in pulse
generators' specifications.

## Decision

- **The API.**
  - Python: `pulse_metrics(samples, sample_rate, *, base_level=None, top_level=None, low=0.1,
    mid=0.5, high=0.9)` in `measurements`, returning
    `PulseMetrics(rise_time, fall_time, width, leading_edge, trailing_edge)`.
  - C#: `Measurements.PulseMetrics(samples, sampleRate, baseLevel, topLevel, low, mid, high)`,
    returning the record `PulseMetrics`.
  - The names are `base_level` and `top_level`, not `base` and `top`, because `base` is a C#
    keyword and the two languages' names must match.
- **The levels.**
  - `base_level` defaults to the first sample, as the step response's `initial` does.
  - `top_level` defaults to the sample farthest from `base_level`: the maximum if
    `max − base ≥ base − min` (both differences rounded, so the comparison is the same in both
    languages), else the minimum. A pulse below its base is a negative pulse, measured the same
    way through `s`.
  - `s[n] = (x[n] − base)/(top − base)` is computed by the step response's code, now shared:
    plain differences, halved if one overflows, refused if a fraction is not a double.
- **The edges.**
  - The leading edge reaches each level as the step response's rise does: the first sample
    with `s ≥ L`, interpolated from the one before.
  - The trailing edge starts after `m`, the first sample with `s ≥ high`. It falls below `L` on
    the segment ending at the first `n > m` with `s[n] < L`. A sample exactly on a level has
    reached it but not fallen below it, so a flat top at the high level is still the top.
  - A pulse that never reaches `high` is a runt (IEEE 181's term). Its rise time, fall time,
    width and trailing edge are NaN; its leading edge is measured if it reaches `mid`.
  - Any time with no crossing is NaN, as in the step response.
- **The rules.** Samples real, finite, at least 2; finite `sample_rate > 0`; finite levels when
  given; `top ≠ base`; `0 < low < mid < high ≤ 1`.

## Consequences

- **One pulse.** Only the first pulse is measured: the trailing edge is the first fall after the
  first top. Period and duty cycle of a pulse train are not built.
- **Ringing on the top.** A dip below `high` after the top starts the trailing edge's high
  crossing, even if the pulse rises again. IEEE 181 handles this the same way, through first
  crossings. Smooth the record first, or lower `high`, to measure past it.
- **Linearity.** Mirror images and offsets give the same times. Scaling by a power of 2 is
  exact, except where differences would be subnormal.
- **Vectors.** The generator works in exact rationals in the samples' own units, placing each
  level at `base + L·(top − base)`. One case is checked by hand: `(0, 0, 1, 2, 2, 1, 0, 0)` at
  1 Hz gives rise 8/5, fall 8/5, width 3 and edges at 2 and 5. A sampled Gaussian checks the
  width `2σ√(2 ln 2)` and the 10–90 % times analytically.
