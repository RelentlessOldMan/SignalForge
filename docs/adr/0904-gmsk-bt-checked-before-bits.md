# ADR 0904: GMSK's `bt` too large is checked before the bits

Status: accepted, 2026-12-16.

## Context

`gmsk_modulate` and `gfsk_modulate` need `c = 2π·bt/√(ln 2)` finite, so `bt` below about
`1.3e307`. Found by the extreme-scalar fuzz: Python checked that only after it had read the bits
and returned the empty result for no bits, so `gmsk_modulate([], 4, 1e308)` gave no samples in
Python and `invalid_argument` naming `bt` in C#. With a bad bit as well (`[2]`), Python named
`bits` and C# named `bt`, against the rule that both languages check in the same order
(ADR 0834).

## Decision

`c` is checked right after `bt` is positive, before the bits, in both languages, as C# already
did. A `bt` too large is rejected even when there are no bits.

## Consequences

- Two vectors (`gmsk_modulate.bt_huge_no_bits`, `bt_huge_bad_bit`) and tests in each language;
  the no-bits vector and both Python tests fail on the old code.
