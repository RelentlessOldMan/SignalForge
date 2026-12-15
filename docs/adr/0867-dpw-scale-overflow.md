# ADR 0867: DPW sawtooth rejects samples past the doubles

Status: accepted, 2026-12-15.

## Context

`dpw_sawtooth` (ADR 0317) scales the difference of squared naive sawtooth samples by `fs/f/4`.
When `f/fs` is below about 2^−1024, that scale overflows; the naive sawtooth cannot move by such a
step, so the difference is 0 and every sample is `0·∞`, NaN. Long before that the method has lost
all precision (the difference rounds to 0 once the step is below about 2^−54), but it returned
finite numbers there.

## Decision

- Any sample that is not finite is `invalid_argument` ("the samples are past the doubles"), as
  for `chirp` (ADR 0866) and the FM and PM modulators (ADR 0764).
- The scale is not recomputed in another order to rescue such calls: with the difference already
  rounded to 0, a finite scale would give 0, not the sawtooth.

## Consequences

- No finite arguments give NaN samples. Calls whose scale is finite are unchanged bit for bit.
