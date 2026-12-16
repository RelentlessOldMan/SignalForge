# ADR 0881: mid/side encoding and stereo width halve first when a sum overflows

Status: accepted, 2026-12-15.

## Context

`mid_side_encode` (ADR 0264) and `stereo_width` (ADR 0267) form `(left + right)/2` and
`(left − right)/2`. With channels near the largest double the sum or difference overflows,
although the result fits: two channels of 1.5e308 gave a mid of `∞`, and a stereo width of 0 on
opposite channels gave `0·∞`, NaN. Found by the scale fuzz extended to functions that take two
arrays, each scaled alone and both together (the follow-up to ADR 0880).

## Decision

- Each value is formed as before. Only where the mid or side (for `stereo_width`: `m` or `s`) is
  not finite, it is formed again from halves: `left/2 + right/2`, `left/2 − right/2`, then times
  `width`. Halving a finite double that does not overflow is exact except in the subnormals, which
  do not arise next to a sum that overflowed.
- Every value that was finite keeps the old result bit for bit. `mid_side_decode` is unchanged:
  `mid + side` past the doubles is a true overflow.

## Consequences

- An output that fits in a double is returned whatever the channels' size; a stereo width above 1
  can still overflow, which is the true result.
- The fuzz's other two-array hits are not scale-free by design: LMS and DFE step sizes are
  absolute, `power_ccdf` levels are in dB, `evm` reports an index, and RLS at `2^1000` squares
  past the doubles inside its inverse correlation, an internal state no level fix can avoid
  without changing the algorithm.
