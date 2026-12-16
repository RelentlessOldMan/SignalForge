# ADR 0880: the GMSK detector decides its sign without overflow or underflow

Status: accepted, 2026-12-15.

## Context

The differential GMSK detector (ADR 0862) decides bit `k` from the sign of
`Im u·Re v − Re u·Im v`, `u` the last sample of the symbol and `v` the first. With samples near
`2^600` both products overflow, and `∞ − ∞` is NaN, which decides 0; near `2^−600` both underflow
to 0, a tie, which also decides 0. A waveform scaled by a power of 2, an exact change, then lost
every bit. Found by a new fuzz that checks each function's output on its input times `2^k`,
`k = ±400, ±600, ±1000`, against the output's learned degree (the follow-up to ADR 0877's fuzz).

## Decision

- Each of the four parts is split into a mantissa `m` (`1/2 ≤ |m| < 1`) and an exponent, as C's
  `frexp`; 0 is `(0, 0)`. With `p = m_a·m_d` and `q = m_b·m_c` (each in `[1/4, 1)` or 0), the
  detector forms `p·2^((e_a + e_d) − (e_b + e_c)) − q`, which is the old difference times
  `2^−(e_b + e_c)`. When `q` is 0 it takes `p`, since the exponent difference could then
  underflow `p` to 0.
- The decision is the sign, so for every input whose products and difference stayed in the normal
  range the bits are the old bits: scaling by a power of 2 commutes with rounding there. Only
  inputs that used to overflow or underflow change.

## Consequences

- The detector's bits no longer depend on the signal's level, as a differential detector's should.
- The cost is four `frexp`s per symbol, small beside the rest of a receiver.
- The other functions the fuzz flagged are not scale-free by design: clippers, quantizers,
  Schmitt triggers and slew limiters have absolute thresholds; hard demappers and LLRs use fixed
  constellations and a noise variance; FM and PM take an absolute phase. `minimum_phase` agreed to
  3e-14 of its largest tap, which is rounding.
