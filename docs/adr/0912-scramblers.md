# ADR 0912: Self-synchronizing scramblers

Status: accepted, 2026-12-16.

## Context

Long runs of equal bits starve a receiver's timing recovery and put spectral lines in the signal.
A scrambler whitens the bits before modulation. The self-synchronizing (multiplicative) form, as
in V.34 (1 + x⁻¹⁸ + x⁻²³), ATM cells (1 + x⁴³) and 10GBASE-R (1 + x³⁹ + x⁵⁸), needs no frame
alignment: the descrambler locks after `m` bits. The additive form is the bits XOR an LFSR
sequence, which `lfsr_sequence` (ADR 0909) already gives.

## Decision

- `scramble(bits, poly, *, seed=0)` and `descramble(bits, poly, *, seed=0)`, C#
  `Coding.Scramble` and `Coding.Descramble(ReadOnlySpan<byte>, long poly, long seed = 0)`.
- The polynomial is written as `lfsr_sequence` writes it: `gᵢ` in bit `i`, bit 0 set, degree
  `m` from 1 to 62 (so the state fits a signed 64-bit integer with room to shift).
- Scrambler: `y[t] = x[t] XOR (XOR over gᵢ = 1, i ≥ 1 of y[t − i])`. Descrambler:
  `x[t] = y[t] XOR (same sum over its input y)`. Scrambling zeros therefore continues the
  `lfsr_sequence` recurrence from the same seed, which ties the two features together in a test.
- `seed` holds the `m` scrambled bits before the stream, `y[−m]` in its most significant bit and
  `y[−1]` in bit 0, the same layout as `lfsr_sequence`'s seed; default 0, in `0 … 2ᵐ − 1`.
  Unlike `lfsr_sequence`, 0 is allowed: a scrambler with zero history is still a scrambler.
- Checked in the order bits, poly, seed; every failure is `invalid_argument`.
- Vectors from a stdlib generator that keeps the history as a list and indexes back by `i`, not a
  register; the first cases by hand.

## Consequences

- One wrong channel bit makes one wrong descrambled bit per term of the polynomial (three for
  V.34), the known cost of self-synchronization.
- Frame-synchronous scramblers (DVB, 802.11) are the additive form and are left to the caller.
