# ADR 0973: Soft Viterbi scales LLRs whose path costs could pass the doubles

Status: accepted, 2026-12-24.

## Context

`viterbi_decode_soft` adds `|L|` along each path. The decision depends only on how the costs
compare, so scaling every LLR by the same factor must not change it, but the costs are sums:
with LLRs `a·[1, −1, −1, 1, 1, −1]` (`K = 3`, generators `[7, 5]`, terminated) and
`a = 10³⁰⁸`, both the message `[1]` (cost `2a`) and `[0]` (cost `3a`) cost +∞, and the tie
kept `[0]`. C# returned it without an error; Python raised `RuntimeWarning`, an error under the
test filter. Found by a deep review of the waveforms and coding modules.

## Decision

- Let `2^e` be the smallest power of two above the largest `|L|` and `b` the bit length of the
  number of LLRs. Every path cost is a sum of at most that many `|L|`, so it is below
  `2^(e + b)`. Where `e + b > 1023`, every `|L|` is multiplied by `2^−(e + b − 1023)` before the
  search, so no cost (rounded) reaches `2^1024`. The hard decisions come from the LLRs as given.
- Scaling by a power of two is exact for magnitudes that stay normal, and then every sum and
  comparison is the same scaled; only an LLR that falls into the subnormals can round.
- LLRs that need no scaling give the same costs as before.

## Consequences

- The decoder decides the same message at any finite LLR scale.
- 2 vectors (one by hand, one by brute force on noisy LLRs then times `2^1020`), the Python
  scale-invariance test at `2^1020`; mutants 4 of 4.
