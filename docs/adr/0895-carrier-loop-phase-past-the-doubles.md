# ADR 0895: a carrier loop whose phase leaves the doubles

Status: accepted, 2026-12-16.

## Context

The decision-directed carrier loops (`qpsk_carrier_tracking` and the 8-PSK, 16-PSK, 16-QAM,
64-QAM and 256-QAM loops; ADRs 0048, 0053, 0784, 0787) accumulate their phase unwrapped:
`φₖ₊₁ = φₖ + kp·eₖ + v`. With gains near the top of the doubles, one step overflows `φ` to ±∞.
C# then took `cos ±∞ = NaN` and carried NaN on through every later symbol, error and phase.
Python raised `math domain error` from `math.cos`, and the 8-PSK and 16-PSK decisions could not
turn a NaN angle into an index. A cross-language differential fuzz that set scalar arguments to
extremes such as `1e308` found it.

## Decision

- An infinite phase gives `cos` and `sin` NaN in both languages, as IEEE 754 does: the corrected
  symbol and the detector output are NaN from then on, and the next phase is NaN. The loop does
  not raise, because its arguments were valid; the gains were too large for the doubles.
- A NaN decision angle picks the first table point. Any point gives the same NaN error.
- C# already did this, and is unchanged. Every finite phase keeps the old path, bit for bit.

## Consequences

- The two languages agree on a diverging loop.
- New vectors `<op>.phase_past_the_doubles` for all six loops (by hand: the first step's error,
  then ±∞, then NaN), and a test in each language.
