# ADR 0987: Channel scalars are real numbers

Status: accepted, 2026-12-25.

## Context

ADR 0978 put scalar arguments through `real` so that a string, bytes, bool, complex number or an
int too large for a double is refused, as a C# `double` cannot hold it, and ADR 0979 made a
NumPy `float32` compute in double. A deep review of the channel module found its own scalars had
been left out: `awgn`'s `es_n0_db`, the `offset_hz`, `phase` and `rate_hz_per_s` of
`frequency_offset` and `frequency_drift`, `phase_noise`'s `linewidth_hz`, and the `gain_db` and
`phase` of `iq_imbalance` and `iq_image_rejection_db` were checked with `math.isfinite` alone. A
bool was taken, a string or `1j` raised `TypeError`, `10**400` raised `OverflowError`, and a
`float32` computed in single precision (`iq_image_rejection_db(np.float32(1), 0.1)` differed from
the double result in the eighth digit). `dc_offset` took `"1+2j"` and `True`, raised `TypeError`
for `None`, and added float32 samples in single precision.

## Decision

Each of these scalars goes through `real` and the function works with the returned float. A new
`_checks.complex_value` does the same for a complex scalar: any `numbers.Number` but a bool,
converted to `complex`, finite in both parts; anything else is `ValueError`. `dc_offset` uses it
and adds in double precision.

## Consequences

- Python only; C#'s `double` and `Complex` parameters can't hold anything else. Error messages
  for a non-finite value now name the one argument (`phase must be a finite number`) rather
  than a pair. The scalar-arguments test covers the eleven channel scalars, a float32 scalar
  against its double, and `dc_offset`'s offset. Mutants 9 of 9.
