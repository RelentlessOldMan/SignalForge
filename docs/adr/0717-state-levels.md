# ADR 0717: State levels by the histogram mode

Status: accepted, 2026-12-03.

## Context

Step response (ADR 0714) and pulse metrics (ADR 0716) need the levels of the two states. By
default they take a single sample: the first, the last or the farthest. On a noisy record one
sample is a poor estimate, and the farthest sample is a noise peak. IEEE 181 estimates each state
from a histogram of the record: the mode of the lower half and the mode of the upper half.

## Decision

- **The API.**
  - Python: `state_levels(samples, *, bins=100)` in `measurements`, returning
    `StateLevels(low, high)`.
  - C#: `Measurements.StateLevels(samples, bins)`, returning the record `StateLevels`.
  - The levels feed the other two directly: `pulse_metrics(x, fs, base_level=r.low,
    top_level=r.high)`.
- **The bins.**
  - `bins` equal bins span the samples' range `[a, b]`. They are closed below and open above,
    except that the last bin also holds `b`.
  - A sample's bin is `⌊t·bins⌋` with `t = (x − a)/(b − a)` rounded. Both languages compute it
    the same way, so they agree on every sample, even one within rounding of an edge. The
    vectors keep their samples away from the edges, where exact arithmetic could disagree.
  - If `b − a` overflows, `t` comes from halves. Halving is exact for samples this large.
- **The halves.**
  - The lower half is the bins whose centres are below the range's midpoint, and the upper
    half those above it. This is decided in integers (`2k + 1` against `bins`), not by
    comparing doubles.
  - With an odd `bins`, the middle bin is in neither half. A record with most of its samples
    halfway between the states (a slow edge) then cannot pull a state to the middle.
  - The bin holding the minimum is in the lower half and the bin holding the maximum is in
    the upper, so neither half is ever empty.
- **The levels.**
  - Each level is the centre of its half's fullest bin (IEEE 181's mode method).
  - A tie goes outward: to the lowest bin for the low state and the highest for the high
    state. Mirroring the record then swaps the levels, except for samples on or within rounding of
    an edge.
- **The default of 100 bins** is MATLAB's `statelevels` default. The bin width, `1 %` of the
  range, bounds each level's resolution.
- **The rules.** Samples real, finite, 1-D, not all equal; integer `bins ≥ 2`.

## Consequences

- **Not built.**
  - IEEE 181's mean method (the mean of each half's samples). Built later, from bin centres
    ([ADR 0719](0719-state-levels-mean.md)).
  - Explicit histogram bounds (MATLAB's `bounds`).
  - Choosing the levels inside `step_response` or `pulse_metrics` themselves. A caller passes
    them explicitly.
- **Resolution.** A level is a bin centre, at most half a bin from the true mode. More bins
  give finer levels but noisier counts.
- **Vectors.** The generator bins the samples in exact rationals and places each level at its
  bin's exact centre. It refuses a sample within `10⁻⁹` of an interior edge. One case is
  checked by hand.
- **Re-review.** A fuzz of 3926 records (2 to 30 samples, 2 to 1001 bins, scales from
  subnormal to `2¹⁰²²`) against the exact binning found every level within `4.5·10⁻¹⁶` of the
  range of the exact one; 59 records with a sample near an edge were skipped. The rounding is
  the centre's, `a + c·(b − a)`, not the binning's.
- **Cost** `O(N + bins)`.
