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
- `measurements` third: 14 sample and impulse-response conversions check with
  `sample_values` before choosing complex or real, and 11 direct conversions (levels and
  edges in dB, offsets, noise figures, gains, powers, percents, MTFs) use `reals`. 10 more
  arguments, 85 bad cases, all failing before; the probe flags only `lempel_ziv_complexity`.
- **Bits take bools.** A bit is a truth value, not a number: the modulation mappers and
  `lempel_ziv_complexity` check that each value is 0 or 1, which `True` and `False` are and
  strings and huge ints are not. `bit_errors` did not check at all, in either language, so
  `[0, 2]` against `[0, 2]` counted no errors; both languages now refuse a value other than 0
  or 1 in either sequence, with two vectors that failed in both before.
- `channel` and `waveforms` last: the Farrow samples check with `sample_values`, and the Farrow
  delays, `color_noise`'s white samples and the waveform vectors (duty, frequencies, amplitudes,
  phases, tables) use `reals`, which now refuses bools in `waveforms` as "must be numbers". 8
  more arguments, 70 bad cases, all failing before. The probe's last flags are by design: bits
  taking bools, counts of `10**400` (`multipath` delays, `schroeder_reverb` combs) that are
  valid counts, and `write_wav` and the stream filters' chunks, where the flag comes from the
  conformance adapter; called directly, each refuses all three.
- **Correction (2026-12-03):** that probe swapped only arrays a vector gave as real numbers, so
  arguments given only as complex (symbols, equalizer inputs, impaired samples) were never
  tried. Swapping those too flagged 42 more ops: 13 in `channel`, 17 in `sync`, 9 in
  `modulation`, 2 in `measurements` and `evm`. `channel` is done: every samples conversion
  checks with `sample_values`, and so do `memory_polynomial`'s coefficients and `multipath`'s
  gains, which now take object arrays of numbers as ADR 0622 says (they refused them, and
  `multipath`'s samples did too). 15 arguments, 120 bad cases, 113 failing before (the other 7
  are `multipath`'s gains, which refused them already). `sync` next: its shared complex
  conversions (the estimators' input, the carrier loop's symbols, Gardner's samples, the
  equalizers' samples, training and initial taps) check with `sample_values`; 21 arguments,
  168 bad cases, all failing before. Then `modulation`: the hard and LLR demappers' symbols and
  `fsk_demod_noncoherent`'s samples; 9 arguments, 72 bad cases, all failing before. Last,
  `evm`'s two sequences, `am_am_pm`'s input and output and `kay_frequency`'s samples; 5
  arguments, 40 bad cases, all failing before. The probe rerun on complex arrays flags no op.
- Python only.
