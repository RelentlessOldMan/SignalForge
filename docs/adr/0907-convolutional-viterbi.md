# ADR 0907: Convolutional codes and hard-decision Viterbi decoding

Status: accepted, 2026-12-16.

## Context

With CRCs (ADR 0906), a link could tell a bad frame from a good one but could not repair it. The
rate 1/n feedforward convolutional code with a Viterbi decoder is the classic forward error
correction for that: the K = 7 (171, 133) code is in deep-space links, 802.11 and DVB.

## Decision

- `convolutional_encode(bits, constraint_length, generators, *, terminate=True)` and
  `viterbi_decode(bits, constraint_length, generators, *, terminate=True)`, C#
  `Coding.ConvolutionalEncode` and `Coding.ViterbiDecode`, in the `coding` / `Coding` module.
- Generators as integers, bit `K − 1 − d` tapping the input `d` steps back: the usual octal
  notation reads the same (the NASA code is `[0o171, 0o133]`). The `n` code bits of each input
  bit are interleaved in the order of `generators`.
- Rate 1/n, feedforward, no puncturing: rate k/n codes, recursive (systematic) codes and puncturing
  can come later as their own decisions.
- `terminate=True` by default: `K − 1` zero tail bits flush the encoder to state 0, the decoder
  ends its path there and drops the tail. Unterminated, the decoder ends at the best state.
- `2 ≤ K ≤ 16`, which keeps the trellis (2^(K−1) states) and its full traceback memory sane;
  generators in `1 … 2^K − 1`, at least one. Checked in the order bits, constraint_length,
  generators, then for the decoder a whole number of `n`-bit groups and, terminated, at least the
  `K − 1` tail groups.
- Hard decision (bits in, Hamming branch metric), full traceback over the whole block. Soft
  decision would take real values and a different metric: a separate function later.
- A fixed tie rule so both languages decode the same bits: at a state, the predecessor whose low
  bit is 0 wins a tie; unterminated, the lowest-numbered state wins a tie at the end.
- Vectors by brute force, not a trellis: the generator encodes by GF(2) convolution and decodes by
  trying all `2^L` messages, keeping only cases where the nearest message is unique, so the tie
  rule never decides a vector; the tie rule is tested by hand in both languages.

## Consequences

- A coded link is `convolutional_encode`, a modulator, a channel, a hard-decision demodulator and
  `viterbi_decode`. The (7, 5) code corrects any 2 errors in a terminated block; the (171, 133)
  code, with free distance 10, any 4.
- Python's decoder is vectorized over the states per step; long blocks with large K are slow in
  Python and memory grows as steps × 2^(K−1).
