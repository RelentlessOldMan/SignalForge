# ADR 0854: The one-signal WriteWav names its signal

Status: accepted, 2026-12-14. Follows ADRs 0841 and 0847 to 0853.

## Context

From the ADR 0841 lead: C# `SignalFiles.WriteWav(path, signal, ...)` passes `[signal]` to the
multi-channel overload, whose checks named `channels`. A sample of 2.0 in `"i16"`, a NaN in a PCM
format, a fractional sample rate, or a byte rate past 32 bits named `channels`, a parameter the
one-signal overload does not have.

## Decision

The multi-channel body moves to a private overload that takes the name used by the errors one
signal can raise (the sample rate, the byte rate, the file size, a non-finite or out-of-range
sample). The public overloads pass `nameof(signal)` and `nameof(channels)`. The errors only a list
can raise (empty, a null entry, mismatched channels, a block align past 16 bits) keep `channels`.

Python raises `ValueError` without a name, so it is unchanged.

## Consequences

- `WavTests.OneSignalErrorsNameSignal` fails on the old code and checks both overloads.
- Mutants 6 of 7. The survivor is the file-size error, which needs a signal past 4 GB to reach;
  it is left untested.
