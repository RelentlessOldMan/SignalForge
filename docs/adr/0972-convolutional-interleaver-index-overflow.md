# ADR 0972: The convolutional interleaver's source index is exact for any B and M

Status: accepted, 2026-12-24.

## Context

`convolutional_interleave` and `convolutional_deinterleave` read `in[t − i·M·B]`. The product
was formed in 64 bits, and with `B = M = 2³¹ − 1` it passes them. C# wrapped it, so interleaving
`[1, 2, 3, 4, 5]` gave `[1, 0, 0, 1, 1]` without an error where it is `[1, 0, 0, 0, 0]`, and
deinterleaving threw `IndexOutOfRangeException`. Python, whose `B` and `M` can be any integer,
raised `IndexError` or `OverflowError`, even for `M = 0`, which is the identity. Found by a deep
review of the waveforms and coding modules.

## Decision

- C#: the read is made only where `M ≤ ⌊t / (i·B)⌋`, which is `t − i·M·B ≥ 0` without forming
  the product; a branch with no cells (`i·B = 0`) passes `in[t]`.
- Python: `M·B` is formed in Python integers. `M·B = 0` returns a copy. Where `M·B` is at least
  the input length, every branch with a cell reaches before the start, so only the branch with
  no cells is kept (branch 0 for the interleaver, `B − 1` for the deinterleaver, none where `B`
  is longer than the input). Otherwise `B ≤ M·B` is below the length and the product fits.

## Consequences

- Both languages give the convention's output for any `B ≥ 1` and `M ≥ 0` their argument types
  can hold; C#'s are `int`.
- 2 vectors simulated with FIFOs capped at the input length (a longer FIFO outputs only its
  starting zeros), a Python test with `B` or `M` up to `10³⁰` and `2⁶³`; mutants 6 of 6.
