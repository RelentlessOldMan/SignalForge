# ADR 0644: Chatterjee's xi from exact sums

Status: accepted, 2026-11-30.

## Context

Chatterjee's xi (ADR 0376) is `1 − N s / (2t)`, with `s = Σ|r_{i+1} − r_i|` and
`t = Σ l_i(N − l_i)`. The conventions say the sums are exact integers, but C# held `s`, `t`
and `N s` in `long` and Python summed `l_i(N − l_i)` in int64. `t` reaches `N³/6`, past
`2^63` from about 3.8 million values, and `N s` can pass it from about 2.1 million. With `y`
in `x`'s order and 4 000 000 values, Python gave 1.000001 and C# 0.999994, where the value
is 0.99999925. The two also rounded the ratio differently: Python divided the exact
integers, C# divided two doubles.

## Decision

- `s`, `t` and `N s` are exact whole numbers: Python ints, summed in int64 by 31-bit halves
  so nothing wraps (ADR 0643), and `Int128` in C#.
- `N s` and `2t` are each rounded to a double once, then divided, as in Kendall's W
  (ADR 0642), so both languages give the same double. The exact ratio, rounded once, can
  differ in the last place (300 007 values in a zigzag order).

## Consequences

- Tests in both languages check `y` in `x`'s order at 2 500 000 and 4 000 000 values and a
  zigzag order at 300 007 and 2 800 000, against values worked out in exact integers.
