# ADR 0910: Puncturing and depuncturing

Status: accepted, 2026-12-16.

## Context

ADR 0907 built rate 1/n convolutional codes and left puncturing for later. Puncturing drops code
bits in a fixed periodic pattern to raise the rate (rate 2/3 or 3/4 from a rate 1/2 mother code)
while keeping one decoder. The receiver puts the dropped positions back as erasures.

## Decision

- `puncture(bits, pattern)`, C# `Coding.Puncture(ReadOnlySpan<byte> bits, ReadOnlySpan<byte>
  pattern)`: keeps bit `i` where `pattern[i mod P]` is 1. The pattern is one flat sequence over
  the code bits **in transmission order** (for a rate 1/2 code, `A₁ B₁ A₂ B₂ …`), not a matrix with
  one row per generator. A flat pattern has no shape to agree on between languages, and the
  per-generator matrices in standards flatten to it column by column.
- `depuncture(llrs, pattern, length)`, C# `Coding.Depuncture(ReadOnlySpan<double>, …, int length)`:
  `length` values, the kept positions filled with the LLRs in order and the punctured ones 0.0.
  An LLR of 0 adds the same cost to both branches in `viterbi_decode_soft`, so it is an erasure.
  The caller passes `length` because the punctured stream alone does not say whether a final
  punctured position belongs to it.
- The bits need not fill whole periods; the pattern simply repeats and is cut where the bits end.
- The pattern holds 0 or 1 and keeps at least one position. Whether the punctured code is
  catastrophic, or decodes well, is not checked: that depends on the code and is the caller's
  choice.
- Puncturing works on bits only; depuncturing on reals only, and places them without checking them
  (`viterbi_decode_soft` refuses non-finite values itself). Hard-decision decoding of a punctured
  code would need erasures in `viterbi_decode`, which takes only 0 and 1; use the soft decoder.
- Checked in the order bits, pattern and llrs (shape), pattern, length, then the number of LLRs,
  named for `llrs`; every failure is `invalid_argument`.
- Vectors from a stdlib generator that walks the positions one by one, with the first cases worked
  by hand.

## Consequences

- A rate 2/3 or 3/4 coded link is `convolutional_encode`, `puncture`, a mapper, the channel,
  a demapper, `depuncture` and `viterbi_decode_soft`.
