# ADR 0961: reading a range of a SigMF recording's captures

Status: accepted, 2026-12-21.

## Context

ADR 0956 gave `read_sigmf` and `read_sigmf_channels` a range, and left `read_sigmf_captures`
without one because a range across captures has to cut segments. A long recording made of several
captures (a receiver retuning) still has to be read a piece at a time, with each piece's
frequency.

## Decision

- `read_sigmf_captures(path, *, start=0, count=None)` (C# `ReadSigmfCaptures<T>(path, start = 0,
  count = null)`) reads samples `start` to `start + count`, with `start` and `count` checked and
  clipped as in ADR 0956, and seeks to read only those bytes.
- Capture j covers samples `a_j` up to the next capture's start, the last one up to the end of
  the file. The result is one segment for each capture from the one in effect at `start` (the last
  with `a_j <= start`) to the last one starting before the range's end; when the range runs to
  the end of the file, through the last capture. Each segment is its capture cut to the range.
- So an empty range gives one empty segment, of the capture in effect at `start`; a range ending
  where a capture starts does not include that capture unless it is the end of the file; and a
  whole read gives what it did before, including an empty last capture that starts at the end.
- A segment's time origin is `time_origin + s / sample_rate`, where `s` is its first sample
  counted from the start of the file, as a whole read's segments and ADR 0956's ranges have.
- Annotations follow ADR 0956 and then ADR 0097: those starting in the range (or anywhere from
  `start` on when the range runs to the end) go to the segment they start in, the last segment
  taking the rest, each moved down to its segment's first sample.
- The metadata, the data size and the captures (first at 0, increasing, none past the end) are
  checked whole, whatever the range.
- A zero sample rate is an invalid argument. Python divided the first segment's time origin by it
  before `Signal` could reject the rate, and raised `ZeroDivisionError` on a whole read too.

## Consequences

- The `read_sigmf_captures` vectors take optional `start` and `count`; the generator cuts the
  whole recording by an overlap rule written apart from the library's search for the first and
  last capture.
- Range reads of `.npz` members are still not built.
