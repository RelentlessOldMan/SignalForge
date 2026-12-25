# ADR 0983: Flags are bools

Status: accepted, 2026-12-25.

## Context

C# flags are `bool`. Python's 41 flag parameters, in 38 public functions (`tone`'s `complex`,
`fft_frequencies`' `shifted`, `crc`'s `reflect_in`, the Lomb–Scargle `center`, the subspace
methods' `forward_backward` and more), used the value's truth: `complex="no"`, `shifted=[0]` or
`terminate=None` were taken as true or false without a word, where the same library refuses a
bool as a number (`real`, `count`). Found by a deep review of the waveforms and coding modules.

## Decision

- A new `_checks.flag` takes a `bool` or NumPy bool and returns a `bool`; anything else is
  `ValueError("<name> must be True or False")`.
- Each public function checks its flags first, before its other arguments, so a bad flag is
  reported as such whatever else is wrong.

## Consequences

- Python only; C# cannot be given a non-bool. A Python test finds every public function with a
  `bool` parameter and calls it with nine kinds of non-bool, expecting the flag's own error, and
  checks that NumPy bools work. Mutants 5 of 5 (the helper and four sites).
