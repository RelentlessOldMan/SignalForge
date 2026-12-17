# ADR 0938: The binary erasure channel

Status: accepted, 2026-12-16.

## Context

The bit-error channels (ADR 0935) flip bits. The third classic memoryless binary channel, the
erasure channel, loses bits and says which: the receiver knows where it has no information.
Its output has three values, so it cannot be bits.

## Decision

- `binary_erasure(bits, erasure_probability, *, seed)`, C# `Channel.BinaryErasure`: each bit is
  erased when a uniform draw is below the probability, as in ADR 0935.
- The output is LLRs, positive for bit 0 as the soft demappers give them (ADR 0039): `1 − 2b`
  for a bit that arrives and `0.0` for an erased one. That is the value `depuncture` (ADR 0910)
  gives a punctured bit, so `viterbi_decode_soft` (ADR 0908) takes the output as it is, and an
  erasure costs nothing on either branch. A magnitude of 1 rather than infinity keeps the
  values finite, as the decoder requires; any common scale decodes the same.
- The shared vectors are the probabilities 0 and 1, which no stream can change.

## Consequences

- Tests check the erasure rate, independence of neighbouring erasures, that the bits that
  arrive are exact, and that a K = 7 code decodes a message with a tenth of its code bits
  erased.
- Erasures with memory (a Gilbert-Elliott erasure channel) are not built.
