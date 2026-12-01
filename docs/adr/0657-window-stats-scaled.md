# ADR 0657: Window figures divide the window by a power of 2

Status: accepted, 2026-11-30.

## Context

`window_stats` returns the coherent gain `Σw / N` and the ENBW `N·Σw² / (Σw)²`. A parity probe
with the window times `2^540` found `Σw²` and `(Σw)²` both past the doubles, so the ENBW was
`∞/∞`, NaN, in both languages. At `2^−540`, `(Σw)²` underflows to 0 and the ENBW was `+∞`, and a
window of values near `2^1023` overflows `Σw` itself. The ENBW does not depend on the scale of the
window; the coherent gain is proportional to it.

## Decision

With `e` the exponent of the window's largest `|w|` (`2^e ≤ |w| < 2^(e + 1)`, 0 when the window is
all 0 or not finite), the window is multiplied by `2^−e` before the sums, and the coherent gain by
`2^e` at the end (`+∞` past the doubles). Scaling by a power of 2 commutes with rounding, so
results that were in range do not change: the windows SignalForge makes have `e` 0 or −1.

## Consequences

- Three vectors: Hann of length 4 at `2^540` and at `2^−540`, and a rectangular window at
  `2^1023`. All three failed in both languages before.
- Mutation checks: not scaling the coherent gain back, or not scaling the window (`e = 0`), each
  failed all three in both languages.
