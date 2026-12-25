# ADR 0985: Modulation check order

Status: accepted, 2026-12-25.

## Context

A deep review of the modulation module found that the two languages check some arguments in a
different order, so a call with two bad arguments named a different one in each (the vectors'
`invalid_argument` can't tell):

- the nine `*_demap_llr`: Python checked the symbols first, C# the noise variance;
- `am_modulate`, `fm_modulate`, `pm_modulate`: Python checked the message first, C# the scale;
- the bit mappers and `fsk_modulate`: Python checked each bit's value, then the count; C#
  checked the count, then each value as it built the labels, after `fsk_modulate`'s phase
  bound. So `psk8_map([2])` was a bad value in Python and a bad count in C#.

## Decision

- Scalars before samples, as C# had and as `am_demodulate` and the other demodulators already
  are in both: Python's demappers and analog modulators move their scale checks first.
- A bit's value before the count, as Python had: C#'s `CheckLength`, which every mapper and
  `fsk_modulate` calls first, checks each bit's value before the count.

## Consequences

- Both languages' tests (`test_check_order.py`, `CheckOrderTests`) call each function with two
  bad arguments and check which one the error names. Mutants 5 of 5.
- C# reads the bits twice in the mappers (`Label` still checks), a cost of one pass.
