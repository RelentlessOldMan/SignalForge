# ADR 0957: reading a range of a `.npy` file

Status: accepted, 2026-12-18.

## Context

WAV files (ADR 0955) and SigMF recordings (ADR 0956) can be read a range at a time. `.npy` files
were still read whole, though they are the other format SignalForge reads long sample arrays from.

## Decision

- `read_npy(path, *, start=0, count=None)` (C# `ReadNpy<T>(path, start = 0, count = null)`) reads
  items `start` to `start + count` of a 1-D array. `read_npy_2d(path, *, start=0, count=None)`
  (C# `ReadNpy2D<T>(path, start, count)`) reads rows `start` to `start + count` of a 2-D array,
  every column. Both seek past the header and read only the bytes those items or rows need: one
  block in C order, and one block per column in Fortran order, where a column's rows are
  contiguous. With no range they return what they did before.
- `count` `None` (null) reads to the end and a larger one is clipped there; `start` may equal the
  length (or the number of rows) but not exceed it; negative or non-integer values are invalid
  arguments, as for WAV and SigMF ranges.
- The header and the data's whole size are checked exactly as before, whatever the range.
- A range counts rows, not columns, because a row is a sample of every channel in the layout
  `write_npy` writes and SignalForge reads multi-channel data in.
- `read_npz` takes no range: its members are read from the archive whole.

## Consequences

- A range costs a header read and a read of its own bytes (one per column in Fortran order). In C#
  a range must fit in one array; a larger one raises an overflow error rather than wrapping.
- The `read_npy` and `read_npy_2d` vectors take optional `start` and `count`; each ranged case's
  expected values are the whole file's hand-derived values sliced.
- Each language's `.npy` parser is now a header step and a decode step, shared by whole reads,
  ranges and `.npz` members.
