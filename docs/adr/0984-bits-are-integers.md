# ADR 0984: Bits are integers

Status: accepted, 2026-12-25.

## Context

The conventions say bits are integers 0 or 1 (`uint8` / `byte`). Python's bit checks compared
values with `== 0 | == 1`, so `1.0`, `np.float32(1)`, `1 + 0j` and an object array holding
`1.0` passed, and a complex bit was cast to `uint8` with only a NumPy warning. C# bits are
`byte`, which can't be given any of those. The checks were in four places: `modulation._bits`
(every mapper, the DPSK and FSK modulators, the coding functions and the bit channels),
`bit_errors`, `lempel_ziv_complexity` and the puncture `pattern`. Found by a deep review of the
modulation module.

## Decision

- A new `_checks.bit_values` takes an array of bools or integers, or an object array of Python
  or NumPy integers and bools, whose values are all 0 or 1, and returns it as `uint8`; anything
  else is `ValueError("<what> must be 0 or 1")`, the message the checks already gave.
- No values are no bits whatever the dtype, since NumPy makes `[]` float64 and the library
  itself passes `[]` (`viterbi_decode_soft`'s code check).
- All four checks use it.

## Consequences

- Python only. The C# conformance runner reads JSON numbers as doubles, so `1.0` and `1` are
  the same to it and no shared vector can tell them apart; the Python test covers eight
  functions with five kinds of non-integer bit, five kinds of integer bit and three empty
  dtypes. Three old Python tests passed float bits and now pass `uint8`. Mutants 9 of 9.
