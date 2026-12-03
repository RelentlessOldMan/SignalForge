# ADR 0709: Python array dtypes checked in every module

Status: accepted, 2026-12-03.

## Context

ADRs 0621 and 0622 refuse bools, strings, bytes, dates and times as numbers, and turn an
int too large for a double into `ValueError`, through `_checks.real_values` and
`sample_values`. ADR 0622 said no array argument took them any more. A probe of
2026-12-03 ran the first passing vector case of each of the 720 ops with each numeric array
argument replaced in turn by a bool array, a digit-string array and an object array holding
`10**400`. It flagged 220 ops: 118 in `dsp` (its `_vector`, `_taps` and `_sos` converted with
no dtype check), 53 in `spectral`, 31 in `measurements` and 18 elsewhere. Most accepted the
bools and strings; the huge int raised `OverflowError`. C# takes `double` arrays and has no
such case.

## Decision

- Every module converts its array arguments through `real_values` (real arguments, after the
  complex check) or `sample_values` (samples that may be complex), as ADRs 0621 and 0622 say.
- `dsp` first: `_vector` checks with `sample_values`, `_taps`, `_sos` and the 2-D CFAR power
  with `real_values`, and a new `_reals` (complex refused, then `real_values`) replaces the
  direct conversions of frequencies, gains, band edges, desired values, weights and comb
  gains. The filters' `process` checks each chunk with `sample_values`.
- The other modules follow, one per change, each rerunning the probe.

## Consequences

- After the `dsp` change the probe flags no `dsp` op. The schroeder reverberator's
  `combs = [10**400]` is still accepted: it is a valid count, a delay past the signal's end.
- `tests/test_numeric_arrays.py` covers 18 more arguments; their 155 bad cases all failed
  before.
- `spectral` second: its `_vector` checks with `sample_values`, the cross-spectrum inputs
  likewise, and 31 direct conversions of frequencies, PSDs, offsets, bands, notches, harmonic
  heights and orders and windows use `reals`, moved to `_checks` so both modules share it.
  The old cross-spectrum functions also refused object arrays of numbers. 14 more arguments,
  123 bad cases, all failing before; the probe flags no `spectral` op.
- Python only.
