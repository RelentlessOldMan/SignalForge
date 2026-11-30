# ADR 0642: Kendall's W from exact whole numbers

Status: accepted, 2026-11-30. Amends ADR 0379.

## Context

`kendall_w` counted the ties `Σ(t³ − t)` in 64-bit integers in both languages, and C# also
formed the denominator `m²(n³ − n) − mΣT` in them. Both wrap past `2^63`: in C#, two raters
of 1 400 000 items in the same order gave −1.47 where W is 1; in both languages, a rater
tying 2 100 000 items against one tying none gave 123 (C#) and 0.167 (Python) where W is
1/2. Python summed `S = Σ(R_j − m(n + 1)/2)²` pairwise and C# left to right, so on large
inputs the two disagreed in the last digits (1 and 1 + 4.4e−12 on the first input).

A look at Kendall's W while moving its per-rater loop to array code led to it.

## Decision

- Mean ranks are whole numbers or halves, so `d_j = 2R_j − m(n + 1)` is a whole number and
  `12S = 3Σd_j²`. The counts, `3Σd_j²` and the denominator are all exact whole numbers:
  Python ints in Python, `Int128` in C#, which holds them for any input that fits in memory.
- `W` is `3Σd_j²` rounded to a double, divided by the denominator rounded to a double: one
  rounding on each side, then the division, the same in both languages. This is not always
  the double nearest the exact ratio (for n = 1 000 003 items ranked `j` and `3j mod n`, it is
  one step above it), but it is what both languages can give bit for bit.

## Consequences

- Both languages give the same double for every input, large ones included.
- Tests check the three large inputs above against their analytical values exactly, and
  small random inputs against the ratio formed from exact fractions.
