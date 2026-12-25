# ADR 0977: Multitone sums past the doubles are summed again at a power-of-two scale

Status: accepted, 2026-12-25.

## Context

`multitone` sums one tone per frequency, sample by sample, in the order given. Each tone is
finite for finite arguments, but a sum in order can pass the doubles where the whole sum does
not: tones at 0 Hz of `M`, `M/2` and `−M` (`M` the largest double) sum to `M/2`, yet `M + M/2`
is `+∞`. C# returned `+∞` silently and Python with a `RuntimeWarning`; a sum truly past the
doubles (`M + M`) came out the same way, where the analog modulators and OFDM in the same
library call such a result `invalid_argument`. Found by a deep review of the waveforms module.

## Decision

- The tones are summed in order as before. A sample whose sum is not finite is summed again, in
  the same order, over its tones times `2^−b`, `2^b` the smallest power of two above the tone
  count (each scaled term is at most `M/2^b`, so `K` of them cannot overflow), and the result
  times `2^b`. Complex samples scale both parts.
- A sample still not finite after scaling back is past the doubles: `invalid_argument`, both
  languages, complex and real.
- Samples whose sum was finite keep their old values.

## Consequences

- The scaled sum is exact up to the bits a tone far below the others loses at `2^−b`, only in
  samples that overflowed before.
- 4 vectors by hand (complex and real, a sum that comes back and one past the doubles); mutants
  6 of 6.
