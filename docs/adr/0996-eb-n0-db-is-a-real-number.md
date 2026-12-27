# ADR 0996: eb_n0_db is a real number

Status: accepted, 2026-12-26.

## Context

The error-rate theory functions of `metrics` take `eb_n0_db`, a C# `double`. Python only
refused NaN, so a deep review of the metrics module found that Python took what a double does not
hold, or held it differently:

- `np.float32` was computed in single precision: `qpsk_ber_theory(np.float32(7.3))` differed from
  the double of the same number in the 7th digit, and `qpsk_ber_rayleigh_theory(np.float32(390))`
  gave 0 where the value is 2.5e-40.
- `True` was taken, a huge int raised `OverflowError`, and a string or complex `TypeError`.

## Decision

`eb_n0_db` follows the scalar rule of ADRs 0978, 0979 and 0987, with infinities allowed, as the
theory functions define them: a real number that is not a bool and fits in a double, converted to
a Python `float` first, NaN refused; anything else is a `ValueError`. A new check,
`extended_real`, does it. C# is unchanged: its `double` already is this.

## Consequences

- Python only; no vector, since JSON has no float32, bool or huge int for both runners.
- Tests in `test_scalar_arguments.py` over every theory function. The float32 test also requires
  a Python `float` result: a NumPy `float32` 0 compares equal to the double 2.5e-311, because the
  double is cast to float32 for the comparison, so equality alone let a mutant survive.
  Mutants 6 of 6.
