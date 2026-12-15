# ADR 0846: Gammatone at any scale

Status: accepted, 2026-12-14. Amends ADR 0161.

## Context

`gammatone` sampled `t^(N−1)·exp(−2π b ERB t)·cos(2π f_c t)` at `t = n/fs` in seconds. The
taps are then divided by the gain, so any constant factor cancels, but in seconds the parts
pass the doubles long before the result does. Found in the review of ADRs 0161 to 0180, in both
languages:

- `gammatone(3e307, 1e308, 8)` and `gammatone(1e119, 1e120, 8)` raised "the response is zero":
  `(n/fs)^3` underflows to 0, and `2π f_c` passes the doubles at `f_c = 3e307`.
- `gammatone(1e119, 1e308, 8)`, whose taps go as `n^3`, raised the same.
- At a tiny rate, `(n/fs)^3` overflows and the taps were `nan`; order 200 at 16 kHz underflowed
  `(n/fs)^199`.

## Decision

The taps are computed in sample time, with the factor `fs^(1−N)` dropped:
`n^(N−1)·exp(−a n)·cos(w n)`, `a = 2π b (ERB/fs)`, `w = 2π (f_c/fs)`, each quotient taken
before the product so neither passes the doubles first.

The envelope is taken relative to its largest tap `m`, in logs:
`exp((N−1) ln(n/m) − a (n − m))`, and 1 at `m`. `m` is the integer next to the continuous peak
`(N−1)/a`, clamped to the taps (first tap 0 for order 1, else 1), and the next tap up if larger.
So every envelope value is at most 1, at any order; tap 0 is 0 above order 1. Where `a` passes
the doubles, every tap but `m` is `exp(−inf) = 0`. With `m` as the reference, `inf·0` never
arises, and the taps are a lone `±1`, as in decimal.

In logs, a tap's relative error is about the ulp of its exponent, `1e-13` at an exponent near
700, far inside the vectors' `1e-11`. The definition in the conventions does not change.

## Consequences

- 8 vectors: `rate_past_the_cube`, `rate_1e120`, `far_before_the_peak`, `high_order` (order 200),
  `very_high_order` (order 5000, `b = 50000`), `wide_band_past_the_doubles` (`b = 30` at
  `f_c = 1e307`, where `2π b ERB` passes the doubles), `infinite_decay` and `spike`. All fail on
  the old code, as do a Python and a C# test. `infinite_decay` and `spike` are a lone tap, where
  even 60-digit decimal underflows, so their values are derived by hand.
- Mutants 19 of 19. The order-5000 case guards the step up to the next tap, order 200 at 128
  taps guards the choice of `m`, and `infinite_decay` guards the special case at `m`.
