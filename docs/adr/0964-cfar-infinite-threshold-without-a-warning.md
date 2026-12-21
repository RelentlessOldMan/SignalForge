# ADR 0964: a CFAR threshold past the doubles without a warning

Status: accepted, 2026-12-21.

## Context

The conventions give a threshold past the doubles as +∞ (ADR 0706). Python's `_cfar_scale_back`
forms it with `np.ldexp`, which emits `RuntimeWarning: overflow encountered in ldexp` there. The
project's warnings filter turns that into an error, so under it `ca_cfar([1.7e308]*3, 0, 1,
1e-300)` raised; a test hid this with `np.errstate`. All six detectors share the function. C# is
silent. Found by a deep review of the CFAR detectors.

## Decision

The `ldexp` runs under `np.errstate(over="ignore")`: +∞ is the documented result, not an error.

## Consequences

- Tests in Python for all six detectors call them with warnings as errors; the old test's
  `errstate` is gone.
- No values change.
