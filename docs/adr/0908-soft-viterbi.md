# ADR 0908: Soft-decision Viterbi decoding from LLRs

Status: accepted, 2026-12-16.

## Context

ADR 0907 added hard-decision Viterbi decoding and left soft decision for later. Soft decisions
gain about 2 dB on an AWGN channel, and SignalForge's demappers (`*_demap_llr`, ADR 0039) already
give the input a soft decoder wants.

## Decision

- `viterbi_decode_soft(llrs, constraint_length, generators, *, terminate=True)`, C#
  `Coding.ViterbiDecodeSoft(ReadOnlySpan<double> llrs, …)`: a separate function, not a flag on
  `viterbi_decode`, since the input type differs.
- The input is LLRs with the demappers' sign, positive for bit 0, so their output feeds the
  decoder directly. Any finite real; no scaling is assumed (the result does not depend on a
  common positive scale).
- The branch cost is the **discrepancy**: the sum of `|L|` over the code bits that disagree with
  the hard decision on `L` (bit 1 where `L < 0`), added in the order of the generators starting
  from 0. The least-cost path is the one maximizing the correlation `Σ (1 − 2c)·L`, since the two
  differ by the constant `Σ |L|`. The costs are non-negative, and with LLRs of `±1` they are the
  Hamming distances, so the soft decoder then gives the hard decoder's answer, ties included.
- Costs in doubles, unreachable states start at +infinity; both languages add the same doubles in
  the same order, so they decode the same bits. The tie rule is ADR 0907's.
- Non-finite LLRs are refused (`invalid_argument`): an infinite LLR would make costs infinite and
  every path tie. A demapper can give ±infinity only past the largest double.
- Checked in the order llrs, constraint_length, generators, then the length rules of
  `viterbi_decode`, named for `llrs`.
- The hard decoder shares the trellis: in C# it now runs on doubles too (Hamming costs are exact
  integers in a double), in Python it keeps int64.
- Vectors by brute force over every message, maximizing the correlation in exact fractions (the
  LLRs are multiples of 1/4, or those times a power of 2), keeping only unique best messages; one
  case is chosen where the soft answer differs from the hard decision on the signs.

## Consequences

- A soft-decision coded link is `convolutional_encode`, a mapper, the channel, `*_demap_llr` and
  `viterbi_decode_soft`.
- LLRs near the largest double can overflow a path cost to infinity and make paths tie; the
  decoder does not rescale them.
