# ADR 0902: A spur threshold whose ratio is past the doubles

Status: accepted, 2026-12-16.

## Context

`phase_noise_spurs` marks band bin `j` a spur when `G > L·10^(threshold_db/10)` (ADR 0116), with
bin powers at or below `1e-20` of the total set to zero. Found by the extreme-scalar fuzz: at
`threshold_db = 1e300` the ratio is past the doubles. Python's `10 ** (t / 10)` raised
`OverflowError`, which crashed its conformance runner. C#'s `Math.Pow` gave `+∞`, and then a group
whose edges are both zero (`L = 0`, common on a clean signal) compared `G > 0·∞ = NaN` and was
dropped, though at any finite threshold such a group is found. So the two languages disagreed,
and neither gave the limit of the finite answer.

## Decision

The ratio is `+∞` past the doubles in both languages, and the test is `G > L·ratio` when `L > 0`
and `G > 0` when `L = 0`. A group over a zero line stands above any ratio. With a finite ratio
nothing changes, since `0·ratio = 0`.

## Consequences

- One vector (`phase_noise_spurs.threshold_past_the_doubles`), by hand: the `real_spur_on_a_line_skirt`
  spectrum at `1e300` dB keeps only its three zero-line groups. The vector and a test in each
  language fail on the old code in both.
- The generator does the same test, so its `L = 0` groups match the libraries'.
