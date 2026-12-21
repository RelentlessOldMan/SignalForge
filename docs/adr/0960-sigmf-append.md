# ADR 0960: appending to a SigMF recording

Status: accepted, 2026-12-21.

## Context

WAV files (ADR 0958) and `.npy` files (ADR 0959) can grow a piece at a time. SigMF is the third
recording format here, and `read_sigmf` / `read_sigmf_channels` already read it a range at a time
(ADR 0956). Unlike the other two, a SigMF data file holds nothing but samples: its length is not
recorded anywhere, so samples can be added without touching the metadata.

## Decision

- `append_sigmf(path, channels)` (C# `AppendSigmf<T>(path, signal)` and
  `AppendSigmf<T>(path, channels)`) adds samples to the end of a recording's `.sigmf-data` file,
  encoded in its `core:datatype` and interleaved frame by frame as `write_sigmf_channels` writes
  them. `channels` is one signal or a non-empty list of them, as many as the recording's
  `core:num_channels`, all of one length.
- The recording must be one `read_sigmf_channels` reads, with the same checks and errors: the
  metadata, the data size as a whole number of frames, and one center frequency across its
  captures. A recording whose captures are at different frequencies is rejected: the new samples
  would join the last capture, and `read_sigmf_channels` could not read that recording anyway.
- Each signal's sample rate must equal `core:sample_rate` and its center frequency the
  recording's, exactly; the kind (real or complex) must be the datatype's, as for
  `encode_samples`. The signals' time origin, units, impedance and metadata are not compared: the
  recording keeps its own, as WAV append does. Their annotations are not added either.
- A recording with a `core:sha512` field in `global` is rejected: the hash would no longer match
  the data, and rewriting it would mean rewriting another writer's metadata.
- The metadata file is not changed. The new samples fall in the last capture. Annotations keep
  their positions.
- The samples are encoded before the data file is opened for writing, so a rejected append, an
  out-of-range integer sample included, leaves the recording as it was. Nothing makes the write
  atomic.
- So appending to a recording `write_sigmf` or `write_sigmf_channels` wrote gives the files that
  writing the joined samples gives.

## Consequences

- An `append_sigmf` vector op copies a fixture recording, appends, and returns the data file's
  bytes; the generator packs the expected bytes with `struct`.
- Not built: appending a new capture (a new frequency), adding annotations while appending,
  updating a `core:sha512`, and appending to `.npz` members.
