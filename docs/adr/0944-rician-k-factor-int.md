# ADR 0944: a Rician K-factor past the doubles

Status: accepted, 2026-12-17.

## Context

`rician_fading` and `rician_doppler_fading` accept any real `k_factor` at least 0, `inf`
included (the line of sight alone). Python's `float()` raises `OverflowError` for an integer past
the doubles, so `k_factor = 10**400` escaped the library's rule that bad arguments raise
`ValueError`.

## Decision

- Python refuses such an integer with `ValueError` ("k_factor must fit in a double"), as
  `real_values` refuses one (ADR 0621), rather than rounding it to `inf`: a caller who means the
  line of sight alone says `inf`. One check, `_k_factor`, now serves both functions.
- C# takes `double`, so nothing changes there. No shared vector: JSON would carry the integer to
  the C# runner as a double, where it means something else.

## Consequences

- Only the exception type changes, for an argument that never worked.
