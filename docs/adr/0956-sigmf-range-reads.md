# ADR 0956: reading a range of a SigMF recording's samples

Status: accepted, 2026-12-18.

## Context

`read_sigmf` and `read_sigmf_channels` read the whole data file. ADR 0955 gave WAV files a range
read; a SigMF recording, often much longer, needs the same to be read a piece at a time.

## Decision

- `read_sigmf(path, *, start=0, count=None)` and `read_sigmf_channels(path, *, start=0,
  count=None)` (C# `ReadSigmf<T>(path, start = 0, count = null)`, `ReadSigmfChannels<T>(path,
  start = 0, count = null)`) read samples `start` to `start + count` of every channel, counting
  one channel's samples (frames), as WAV ranges do. They seek into the data file and read only
  those bytes. With no range they return what they did before.
- `count` `None` (null) reads to the end, and a larger one is clipped there; `start` may equal
  the number of frames (no samples) but not exceed it; negative or non-integer values are invalid
  arguments, as WAV ranges are.
- The metadata and the data file's size are checked exactly as before whatever the range: the
  file must be a whole number of samples and of frames.
- The time origin is `time_origin + start / sample_rate`, the rule `read_sigmf_captures` already
  uses for a capture's first sample.
- Annotations are treated as a capture segment treats them (ADR 0097): one is kept when its
  `core:sample_start` is at or after `start` and before `start + count`, or anywhere at or after
  `start` when the range runs to the end of the file; a kept one's `core:sample_start` becomes
  `core:sample_start − start`, its other fields unchanged. One starting before the range is
  dropped even if its span reaches into it, as it is from a later capture's segment. A whole
  read keeps every annotation, as before.
- `read_sigmf_captures` takes no range. A range across captures would have to cut segments, and
  nothing needs that yet.

## Consequences

- A range costs a seek and a read of its own bytes. In C# a range must fit in one array; a larger
  one raises an overflow error rather than wrapping.
- The `read_sigmf` and `read_sigmf_channels` vectors take optional `start` and `count`. Each
  ranged case's expected record is the whole record with its samples sliced, its time origin
  moved and its annotations picked and moved by the rules above.
- A range read of the captures and `.npy` ranges are still not built.
