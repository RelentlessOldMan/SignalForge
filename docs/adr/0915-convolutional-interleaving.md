# ADR 0915: Convolutional interleaving

Status: accepted, 2026-12-16.

## Context

The block interleaver (ADR 0911) needs a whole block before it can send anything, and the
deinterleaver waits for a whole block too. Forney's convolutional interleaver spreads bursts as
well with about half the delay and memory, and works on a stream. DVB-S and DVB-C put one (B = 12,
M = 17) between Reed–Solomon and the convolutional code.

## Decision

- `convolutional_interleave(values, branches, delay)` and `convolutional_deinterleave(values,
  branches, delay)`, C# `Coding.ConvolutionalInterleave<T>` and
  `Coding.ConvolutionalDeinterleave<T>(ReadOnlySpan<T>, int branches, int delay)`.
- A commutator sends value `t` to branch `i = t mod B`, starting at branch 0. In the interleaver,
  branch `i` is a FIFO of `i·M` cells; in the deinterleaver, `(B − 1 − i)·M`. Branch 0 of the
  interleaver passes straight through, as in DVB. Each cell is visited once per commutator turn,
  so `out[t] = in[t − i·M·B]` in the interleaver and `in[t − (B − 1 − i)·M·B]` in the
  deinterleaver.
- Every cell starts at zero (`default(T)` in C#), so the first outputs are zeros. The length is
  unchanged: this is one block of a stream, and the caller appends `(B − 1)·M·B` fill values to
  flush the tail. The pair delays every value by that much.
- The deinterleaver takes the same `B` and `M` as the interleaver it undoes.
- `branches` at least 1, `delay` at least 0 (0 is the identity). Checked in the order values
  (shape), branches, delay; every failure is `invalid_argument`. Any 1-D array; the dtype is kept.
- No state is carried between calls; a caller that streams in pieces keeps the tail itself.
- Vectors from a stdlib generator that simulates real FIFOs and a commutator, not the index
  formula; the first case by hand.

## Consequences

- After deinterleaving, a burst of up to `B` channel errors lands at least `M·B − 1` positions
  apart.
- Helical and random interleavers are not built.
