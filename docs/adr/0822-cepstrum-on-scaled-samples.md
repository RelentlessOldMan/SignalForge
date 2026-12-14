# ADR 0822: Real cepstrum and minimum phase on scaled samples

Status: accepted, 2026-12-14. It amends ADRs 0151 and 0153, from the review of ADRs 0141 to
0160.

## Context

`real_cepstrum` took the FFT of the samples as given. Near the largest double a bin passed it:
`[1e308, 1e308, 0]` gave `inf` in every value, `minimum_phase` of such samples gave NaN, and
`cepstrum_pitch` lost its peak. On subnormal samples the twiddle products lost digits:
`3·2^−1073·(1, 1/3)` gave `c[0]` −742.670 for −742.648. Both languages did this.

## Decision

The samples are divided by `2^s` exactly, where `s` is 0 when the largest sample's exponent is
within 500 of 0 and that exponent otherwise. `ln|X|` of the samples is `ln|X|` of the scaled
ones plus `s·ln 2` at every bin, so only `c[0]` moves: `real_cepstrum` adds `s·ln 2` to it.
`minimum_phase` folds the scaled cepstrum; `c[0]` adds to every bin of `FFT(ĉ)`, so its
`s·ln 2` is the factor `2^s` on the result, applied once at the end. The result passes the
doubles only if it is itself past them.

`s` stays 0 within 500 of 0, so every result there is the old one to the bit: bins at most
`M·2^501` cannot overflow, and a bin below `2^−1022` with samples at least `2^−500` lies more
than 500 binary orders under the largest, far below the FFT's rounding. Scaling always would have
changed the last bits of every result, since `ln(m·2^s)` and `ln m + s ln 2` round differently.

## Consequences

- `cepstrum_pitch` uses the cepstrum from quefrency 1, which does not move with scale, so it is
  fixed too.
- A subnormal `minimum_phase` result still rounds to a multiple of `2^−1074`; that rounding is
  in the result, not the method.
- Three vectors by hand: real cepstra of `1.75·2^1023·(1, 3/4)` and `3·2^−1073·(1, 1/3)` from
  the series of ADR 0151, and the minimum phase of `1.75·2^1023·(1, 1/4)`, which is itself;
  a fourth, the minimum phase of `3·2^−1073·(1, 1/3)`, also passed on the old code.
