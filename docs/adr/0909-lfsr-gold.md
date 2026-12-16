# ADR 0909: LFSR sequences and Gold codes

Status: accepted, 2026-12-16.

## Context

`prbs` gives the ITU-T O.150 sequences, which have two-term feedback (`xᵐ + xᵏ + 1`) and fixed
orders. Spread-spectrum and ranging work (GPS C/A codes, CDMA scrambling) needs any feedback
polynomial and Gold codes, the XOR of two m-sequences, whose cross-correlation is bounded for a
preferred pair.

## Decision

- `lfsr_sequence(poly, num_bits, *, seed=None)`, C# `Waveforms.LfsrSequence(long poly, int numBits,
  long? seed = null)`: a Fibonacci LFSR for `1 + Σ gᵢxⁱ`, the recurrence
  `a[t] = XOR over gᵢ = 1 of a[t − i]`. This is `prbs`'s convention, so the O.150 polynomial gives
  `prbs`'s bits from the same seed.
- `poly` is one integer with `gᵢ` in bit `i`, as written in most tables (GPS G1 is
  `x¹⁰ + x³ + 1` = `0b10000001001`; octal tables such as Peterson's read directly). Bit 0 must be set
  (otherwise the register is not invertible and the sequence is not periodic from the start);
  degree `1 … 30`, so a period fits an `int`. C# takes a `long` so a too-wide value is refused rather
  than truncated by the caller.
- `seed` is the first `m` bits, `a[0]` in its most significant position (as in `prbs`), in
  `1 … 2ᵐ − 1`; the default is all ones.
- `gold_code(poly1, poly2, shift)`, C# `Waveforms.GoldCode(long, long, long)`: one period,
  `c[t] = a[t] XOR b[(t − shift) mod N]`, `N = 2ᵐ − 1`, both sequences from all ones. Degree
  `2 … 24` (a 16 M chip period is the largest kept in memory), the same for both, `shift` in
  `0 … N − 1`. `shift` delays the second sequence, which makes GPS's "G2 delay" table usable as is:
  PRN 1 is `gold_code(G1, G2, 5)`.
- Whether the polynomials are primitive, or a preferred pair, is not checked: that costs a
  factorization, and other pairs are legitimate (Kasami's construction uses them). Gold's
  three-valued bound holds only for a preferred pair; the docs say so.
- Checked in the order poly, num_bits, seed and poly1, poly2, shift; every failure is
  `invalid_argument`.
- Vectors from a stdlib generator that runs the recurrence directly; it checks all 32 GPS C/A PRNs
  three ways (the register with the phase-selector taps of IS-GPS-200, the G2 delay, and the
  published first 10 chips in octal).

## Consequences

- A GPS C/A code, or any Gold family, is one call; with `prbs` and `zadoff_chu` this covers the
  common spreading and synchronization sequences.
- Galois-form registers and other output conventions (Gold codes from a different start state)
  are a seed or a shift away; they are not separate options.
