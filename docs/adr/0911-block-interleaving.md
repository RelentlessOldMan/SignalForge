# ADR 0911: Block interleaving

Status: accepted, 2026-12-16.

## Context

A Viterbi decoder corrects scattered errors well and bursts badly. An interleaver between the
encoder and the channel spreads a burst over many code words. The row-column block interleaver
is the simplest and most common one.

## Decision

- `block_interleave(values, rows, columns)` and `block_deinterleave(values, rows, columns)`, C#
  `Coding.BlockInterleave<T>` and `Coding.BlockDeinterleave<T>(ReadOnlySpan<T>, int, int)`.
- Each block of `R·C` values is written into an `R × C` array **row by row** and read out
  **column by column**: `out[c·R + r] = in[r·C + c]`. Writing rows and reading columns is the
  common textbook form; the other reading is the same function with `R` and `C` swapped, so it
  needs no option.
- The deinterleaver takes the same `R` and `C` as the interleaver it undoes, so a link passes one
  pair to both ends; it equals the interleaver with the two swapped.
- The length must be a whole number of blocks; several blocks are interleaved one after another.
  Padding a short last block is the caller's choice (zeros, or a known pattern), not built in.
- Any 1-D array of any element type: bits before mapping, LLRs after demapping, or symbols. Python
  keeps the dtype; C# is generic.
- `rows` and `columns` are integers of at least 1. Checked in the order values (shape), rows,
  columns, then the length, named for `values`; every failure is `invalid_argument`.
- Vectors from a stdlib generator that fills a list of rows and reads its columns, the first cases
  by hand. The C# runner passes values as doubles.

## Consequences

- A burst of up to `R` errors in the channel reaches the decoder at least `C − 1` positions
  apart.
- Convolutional (Forney) and random interleavers are not built.
