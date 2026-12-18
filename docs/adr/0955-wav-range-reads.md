# ADR 0955: reading a range of a WAV file's frames

Status: accepted, 2026-12-18.

## Context

`read_wav` read the whole file into memory and decoded every frame. A long recording read a piece
at a time, the first step toward the streaming reads listed under Not built, needs a reader that
skips to the frames it wants without reading the rest.

## Decision

- `read_wav(path, *, start=0, count=None)` (C# `ReadWav(path, start = 0, count = null)`) reads
  frames `start` to `start + count` of every channel. It walks the chunk headers by seeking, then
  reads only those frames' bytes. With no range it returns what it did before.
- `count` is `None` (null) for "to the end" and is clipped at the end, as a file read is, so a loop
  can read blocks until one comes back short. `start` may equal the frame count (no frames) but
  not exceed it. Negative or non-integer values are invalid arguments, as is a start past the end.
- Each signal's time origin is `start / sample_rate`, the time of its first frame (conventions:
  `t[n] = time_origin + n / sample_rate`). The two languages divide the same two doubles.
- The file is checked exactly as before, including the data chunk's whole size against the file,
  whatever the range.

## Consequences

- A range costs a seek and a read of its own bytes, whatever the file's length. In C# a range must
  fit in one array (under 2^31 bytes). A larger range raises an overflow error rather than
  wrapping.
- The `read_wav` vectors take optional `start` and `count`. A ranged case's expected record adds
  `time_origin`. The cases slice the frames the generator decodes from the fixture bytes.
- Streaming writes, and ranges for SigMF and `.npy` files, are still not built.
