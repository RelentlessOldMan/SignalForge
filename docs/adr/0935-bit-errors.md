# ADR 0935: Binary symmetric and Gilbert–Elliott bit errors

Status: accepted, 2026-12-16.

## Context

The coding module has CRCs, convolutional, Hamming and interleaving codes, but the only way to
put errors into bits was to modulate, add noise and demodulate. Codes are compared on simpler
channels first: the binary symmetric channel, and for interleavers, which exist to spread
bursts, a channel with bursts. The Gilbert–Elliott model is the usual one: a good and a bad
state, each with its own error probability.

## Decision

- `binary_symmetric`, `gilbert_elliott` and `gilbert_elliott_error_rate` in the channel module,
  C# `Channel.BinarySymmetric`, `GilbertElliott` and `GilbertElliottErrorRate`, on bits as the
  coding module takes them.
- The four Gilbert–Elliott probabilities are all arguments, with no defaults: Gilbert's model
  (a clean good state) and Elliott's differ only in them, and any default would be a choice
  between papers.
- The first state is drawn from the stationary distribution, so the error rate holds from the
  first bit and no warm-up is needed. A chain that cannot move (`p_gb = p_bg = 0`) has none and
  is rejected.
- An event happens when a uniform draw on `[0, 1)` is below its probability, so probabilities
  0 and 1 give results no stream can change: the shared vectors are those cases, the error
  rate, and the rejections.

## Consequences

- Tests check the rates, the mean burst length `1/p_bg` of the classic Gilbert channel, the
  chance an error follows an error, and that the first state is stationary, over 10⁵ draws or
  more.
- Erasure channels and soft-output (log-likelihood) channels on bits are not built.
