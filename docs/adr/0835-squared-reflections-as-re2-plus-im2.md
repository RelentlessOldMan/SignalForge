# ADR 0835: Squared reflections as re² + im²

Status: accepted, 2026-12-14. From the review of ADRs 0141 to 0160.

## Context

The lattice recursions use `1 − |k|²` for a complex reflection coefficient `k`. C# computed
`|k|²` as `re² + im²` everywhere. Python computed it as `abs(k)²`, which rounds the hypot first
and then squares it. The two differ in the last bit for about a quarter of reflections, and
`abs(k)²` is the less accurate one in most of those.

At `k = (1 + i)/2`, `re² + im²` is exactly `1/2`. `abs(k)²` is `1/2 − 2^−54`, so
`levinson([2, 1 + i], 1)` gave an error of `1 − 2^−53` in Python and exactly 1 in C#. Seven
Python functions were affected: `levinson`, `burg`, `schur`, `lpc_to_reflection`,
`ar_spectral_flatness`, `reflection_to_autocorrelation` and `lpc_to_autocorrelation`.

## Decision

- Python computes `|k|²` as `re² + im²` in every lattice recursion, through `_abs2` or
  `k.real**2 + k.imag**2`, as C# does.
- C# is unchanged.

## Consequences

- 4 vectors are exact dyadic hand values at a tolerance of `1e-16`. The fifth,
  `reflection_to_autocorrelation.complex_exact`, passes on the old code too: its tolerance is
  relative to the largest value.
- 7 Python tests: 6 check hand values, and Burg's checks its error recurrence. 2 C# tests pin
  the same values in C#.
- The products in `ar_spectral_flatness` and `lpc_to_autocorrelation` still use NumPy's `prod`,
  whose order may differ from C#'s running product for long inputs. That is not changed here.
