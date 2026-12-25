# ADR 0978: Scalar arguments are real numbers in every Python function

Status: accepted, 2026-12-25.

## Context

Most Python functions pass a scalar real argument through `real` (ADR 0621's scalar
counterpart), which refuses bools, strings and ints too large for a double. A few compared the
raw argument instead (`not 0 < sample_rate < math.inf`): `tone`, `multitone`,
`frequency_offset`, `frequency_drift`, `phase_noise`, `fft_frequencies`, `vrms_to_dbm`,
`dbm_to_vrms`, `awgn`'s `signal_power` and the `Signal` constructor. They took `True` as a sample
rate of 1, raised `TypeError` for a string or a complex number and `OverflowError` for `10**400`,
where a C# `double` cannot hold any of these. `Signal(x, 10**400)` was accepted and stored the
400-digit int as its sample rate. `Signal` did not check `center_frequency` or `time_origin` at
all, so a string was stored. Found by a deep review of the waveforms module.

## Decision

- A new `_checks.positive` is `real` followed by the positive-and-finite check. It replaces each
  of these comparisons; `awgn`'s `signal_power` goes through `real` before its check.
- `Signal` stores `sample_rate`, `impedance`, `center_frequency` and `time_origin` as `float`.
- `center_frequency` and `time_origin` must be real numbers that are not bools and fit in a
  double, but may be NaN or infinite. That is what C# accepts; requiring them to be finite would
  change both languages and is recorded as open in the status doc.
- Python only: C# takes `double`. No vectors, since the runners pass JSON numbers that both
  languages already take; Python tests cover each argument with strings, bytes, bools, `None`
  (where not optional), lists, arrays, a complex number and `10**400`.

## Consequences

- Each of these refuses a bad argument with `ValueError`, as the rest of the library does.
- Mutants 7 of 7.
