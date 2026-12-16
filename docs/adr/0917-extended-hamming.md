# ADR 0917: Extended Hamming codes

Status: accepted, 2026-12-16.

## Context

A Hamming code (ADR 0914) corrects one error per block but turns two errors into a third, silently.
Memory ECC, many telemetry links and the inner codes of product codes use the extended code
instead: one more parity bit over the whole block raises the minimum distance to 4, so one error
is corrected and two are detected (SECDED).

## Decision

- `extended_hamming_encode(bits, parity_bits)` and `extended_hamming_decode(bits, parity_bits)`,
  C# `Coding.ExtendedHammingEncode` and `Coding.ExtendedHammingDecode(ReadOnlySpan<byte>, int
  parityBits)`.
- The block is `hamming_encode`'s positional block with the overall parity bit appended last, so
  the first 2ʳ − 1 bits of each block are exactly the Hamming code and the syndrome still names
  the position in error. `r` in 2 … 16, as for the Hamming code.
- Decoding returns a result, `ExtendedHammingDecoding(bits, status)`, not just bits: detection is
  the point of the code, and a caller needs to know which blocks are not to be trusted. Status per
  block: 0 clean, 1 one error corrected (in the overall bit too), 2 an even number of errors found.
  A status-2 block's data are returned as received, not zeroed or dropped, so the output length
  never depends on the channel.
- Status as `uint8` / `byte`, like the bits.
- Checked in the order bits, parity bits, length, as for the Hamming code; every failure is
  `invalid_argument`.
- Vectors from a stdlib generator that decodes by exhaustive nearest-codeword search: a unique
  nearest codeword at distance 0 or 1, or a tie at distance 2. The (8, 4) cases are by hand.

## Consequences

- Three errors in a block look like one and are miscorrected, with status 1.
- Shortened codes (fewer data bits per block) are left to the caller, by padding with zeros.
