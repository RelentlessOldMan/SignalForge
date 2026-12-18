# ADR 0958: appending samples to a WAV file

Status: accepted, 2026-12-18.

## Context

ADRs 0955 to 0957 let a long recording be read a piece at a time, but a WAV file can still only be
written whole. A recorder or a long simulation needs to write one piece at a time without holding
the whole recording: the first of the streaming writes listed under Not built.

## Decision

- `append_wav(path, channels)` (C# `AppendWav(path, signal)` and `AppendWav(path, channels)`)
  adds frames to the end of the `data` chunk of an existing WAV file, in the file's own sample
  format. `channels` is one real `Signal` or a list of them, as for `write_wav`: as many as the
  file has channels, all the same length, each with the file's sample rate. Only the samples are
  used; time origins, units and metadata are ignored, as `write_wav` ignores them.
- The file must be one `read_wav` reads: it is checked the same way, with the same errors, and
  the first `data` chunk is the one grown. Samples are encoded exactly as `write_wav` encodes
  them, with the same range and non-finite checks.
- Every check and the encoding happen before the file is touched, so a rejected append leaves it
  as it was. A failure while writing (a full disk) can leave it part-written; nothing makes the
  write atomic.
- Bytes after the `data` chunk and its pad (cue points, labels, text tags, unknown chunks) are
  kept and moved, unchanged, to after the new samples and the new pad. Cue positions stay valid,
  since appending adds frames after them.
- Sizes rewritten: the `data` size (to the new frame count × block align), the RIFF size (to the
  file length − 8, whatever it held before), and the first 4 bytes of the first `fact` chunk
  before `data`, when there is one of at least 4 bytes, to the new frame count. A `data` size or
  RIFF size past `2^32 − 1` is an invalid argument and leaves the file as it was.
- So appending to a file `write_wav` wrote gives the bytes `write_wav` writes for the joined
  samples, with the same tags and cues.
- The file is opened for reading and writing and only the header fields, the new samples and the
  moved tail are written; the existing samples are neither read nor rewritten.

## Consequences

- A recording can be built from pieces of any size, each costing its own bytes plus the tail
  after `data` (usually a few hundred bytes of tags).
- An `append_wav` vector op copies a fixture, appends, and returns the file's bytes; the expected
  bytes are packed by the generator with `struct`.
- Appending to SigMF and `.npy` files is not built.
