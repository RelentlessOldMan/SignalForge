# ADR 0894: fractional-octave bands below the normal doubles

Status: accepted, 2026-12-16.

## Context

`octave_bands` (ADR 0167) finds the band indices from `log10(f/1000)` and each centre as
`1000·10^e`, with `e = 3(x + shift)/(10b)`. Below about 2^-1012, `f/1000` is subnormal or 0, and
`10^e` is subnormal before the factor 1000 restores it. For `min_frequency` 1e-320, both languages
returned centres off by up to 7% (1.0494e-320 for 1000·10^-322.8). For 2.2e-321, `f/1000` rounds
to 0. Python then raised `math domain error`, and C# returned no bands. A cross-language
differential fuzz that set scalar arguments to extremes such as `5e-324` found it.

## Decision

- Below 2^-1012 the index bound uses `log10 f − 3`; above, `log10(f/1000)` as before.
- Where `e ≤ −300` the centre is `10^(3 + e)`, one power of 10; above, `1000·10^e` as before.
- Every normal input keeps the old path, bit for bit.

## Consequences

- The centres are accurate to the subnormals' own rounding for every positive frequency.
- New vectors `octave_bands.subnormal` (68 octave bands from 1e-320 to 2e-300) and
  `octave_bands.kilo_underflow` (`min / 1000` rounds to 0), both from the definition, and a test
  in each language.
