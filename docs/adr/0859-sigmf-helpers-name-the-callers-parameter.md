# ADR 0859: The SigMF helpers name the caller's parameter

Status: accepted, 2026-12-15. Follows ADRs 0841 and 0847 to 0858.

## Context

From the ADR 0841 lead, in C#, the private JSON helpers that the SigMF readers and writers share
threw `ArgumentException` with no `ParamName`:

- When writing: `CheckAnnotations` and `SampleIndex` on a bad `core:annotations` list, `WriteValue`
  on metadata JSON cannot hold (nested past `MaxDepth`, an integer past 64 bits, a non-finite
  float, a key that is not a string, a value of another type), and `Text` on a lone surrogate.
  A reserved metadata key named `signal` from every writer, `WriteSigmfChannels` and
  `WriteSigmfCaptures` included.
- When reading: `Obj`, `Num` and `CheckAnnotations` on a top level, `global`, capture or
  `signalforge:metadata` that is not an object, a sample rate, frequency, time origin or impedance
  that is not a finite number, and a bad annotations list; and the capture split behind
  `ReadSigmfCaptures` on starts that are not 0 first, in order, and within the samples.

## Decision

Each helper takes the caller's parameter name. `WriteSigmf` names `signal`, `WriteSigmfChannels`
`channels` and `WriteSigmfCaptures` `segments`; the three readers name `path`, as their other
errors already did. Errors in the JSON the reader parses were already caught and named `path`.

Python raises `ValueError` in each case, with no name; messages are not compared between the
languages, so nothing changes there.

## Consequences

- `SigmfNameTests` fails on the old code in 31 of its 32 cases; the lone surrogate on reading
  passed already and stays as a guard.
- With this the ADR 0841 scan's list is done.
- Mutants 39 of 40. The survivor names the annotation start that `WriteSigmfCaptures` reads
  again when it moves a segment's annotations; `SigmfMeta` has checked them by then, so it never
  throws.
