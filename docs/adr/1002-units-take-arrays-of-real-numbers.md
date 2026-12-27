# ADR 1002: The units conversions take arrays of real numbers

Status: accepted, 2026-12-27. It applies ADR 0621 to the units module. Python only.

## Context

ADR 0621 says a Python array of real numbers takes integer, unsigned and floating dtypes, or
object arrays of real numbers that are not bools and fit in a double. It refuses everything
else with `ValueError`. A deep review of the units module found that its sixteen conversions
(dB, dBm, mel, ERB, Bark and the A and C weightings) skipped this check. They used
`np.asarray(x, dtype=np.float64)`, which:

- took bools, digit strings and bytes, and datetime64 and timedelta64 values, as numbers;
- raised `TypeError` for complex values and dates, and `OverflowError` for an int too large
  for a double;
- turned `None` into NaN in `db_to_lin`, `db_to_amp`, `dbm_to_w` and `dbm_to_vrms`, so those
  returned NaN instead of failing.

C# takes `double` and has none of these cases.

## Decision

Each conversion reads its array argument with `reals` (refuse complex, then `real_values`).
Every number that was taken before is taken the same, as the same double. NaN and the
infinities are still left to each function's own range check.

## Consequences

- `test_units_arrays.py` runs eleven kinds of bad input and five kinds of good input through
  all sixteen functions. Before the change, 151 of the 176 refusals failed.
- Mutants 7 of 7.
