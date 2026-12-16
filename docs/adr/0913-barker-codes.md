# ADR 0913: Barker codes

Status: accepted, 2026-12-16.

## Context

A Barker code is a ±1 sequence whose aperiodic autocorrelation sidelobes are all at most 1 in
magnitude, the best possible for a binary code. They are used for frame sync words, for pulse
compression in radar, and as the spreading code of 802.11 DSSS (length 11). Codes exist only for
lengths 2, 3, 4, 5, 7, 11 and 13; none of odd length beyond 13 exists, and no longer even one is
known.

## Decision

- `barker_code(length)`, C# `Waveforms.BarkerCode(int length)`, in waveforms beside the other
  sequences; a new float64 / `double[]` array of +1 and −1.
- Each code starts with +1. Negation, reversal and negating every other value keep the property, so
  each length has several equivalent forms; the table gives the usual one. Lengths 2 and 4 each
  have two codes that are not equivalent: `+−` (not `++`) and `++−+` (not `+++−`) are chosen, the
  first form in most tables.
- Any other length is `invalid_argument`, named for `length`.
- Expected values are the published table, checked independently by the stdlib generator: it
  searches all 2ⁿ ±1 sequences for `n` up to 13 and asserts that codes exist for exactly the seven
  lengths and that each table entry is one of them.

## Consequences

- A matched filter on a Barker code gives a peak of `n` against sidelobes of at most 1.
- ±1 floats rather than bits, since the property is about the ±1 form; `(1 − b) / 2` gives bits.
