# ADR 0914: Hamming codes

Status: accepted, 2026-12-16.

## Context

The Hamming codes are the simplest block codes that correct an error: (7, 4), (15, 11) and so on,
one error per block, with a decoder that is a few XORs. They are the usual first block code and a
building block (with an extra parity bit, SECDED memory).

## Decision

- `hamming_encode(bits, parity_bits)` and `hamming_decode(bits, parity_bits)`, C#
  `Coding.HammingEncode` and `Coding.HammingDecode(ReadOnlySpan<byte>, int parityBits)`; `r =
  parity_bits` in 2 … 16, `n = 2ʳ − 1`, `k = n − r`.
- **Hamming's positional form**, not a systematic one: in each block the positions are numbered
  1 … n, the data bits fill the positions that are not powers of two in order, and parity bit `2ʲ`
  makes the XOR over the positions with bit `j` set zero. Then the XOR of the positions that hold a
  1 is 0 for a codeword, and after one error it is that error's position, so the decoder needs no
  table. A systematic form is a fixed permutation of this one; which permutation varies by
  standard, so none is chosen.
- `r = 2` is allowed: it is the (3, 1) repetition code.
- The encoder takes a whole number of blocks of `k`, the decoder of `n`; no padding. The decoder
  returns the data bits only, after correcting one error per block; it does not report the
  syndrome. Two or more errors decode to a wrong codeword, as for any perfect code.
- Checked in the order bits, parity_bits, then the length (named for `bits`); every failure is
  `invalid_argument`.
- Vectors from a stdlib generator that encodes position by position and decodes by exhaustive
  nearest-codeword search over all 2ᵏ codewords for `r ≤ 4`, not by syndrome; the (7, 4) cases by
  hand.

## Consequences

- Extended Hamming (SECDED), shortened codes and other block codes (BCH, Reed–Solomon) are not
  built.
