# ADR 0974: OFDM transforms a block near the largest double at a power-of-two scale

Status: accepted, 2026-12-24.

## Context

`ofdm_modulate` and `ofdm_demodulate` take a unitary DFT of each block. The DFT's sums can pass
the doubles where the result does not: `ofdm_modulate([10³⁰⁸, 10³⁰⁸, 0, 0], nfft=4,
cp_len=0)` has `x[0] = (1/2)(2·10³⁰⁸) = 10³⁰⁸`, but the sum `2·10³⁰⁸` overflowed. C# returned
NaN there without an error; Python raised `RuntimeWarning` (an error under the test filter) and
returned `inf + nan·j` with warnings off. A result that is itself past the doubles (`[M, M, M, M]`,
`M` the largest double, gives `x[0] = 2M`) came out as inf or NaN too. Found by a deep review
of the modulation module.

## Decision

- Each block is transformed as before. A block with a value that is not finite (the input is
  finite, so a sum passed the doubles) is transformed again from its values times `2^−e`,
  `2^e` the smallest power of two above its largest `|Re|` or `|Im|`, multiplied by the
  unitary gain, and scaled back by `2^e`. The scaling is exact for parts that stay normal.
- If a value is still not finite after scaling back, the result is past the doubles:
  `invalid_argument`, as for the analog modulators in the same module.
- Blocks with finite transforms keep their old values.

## Consequences

- Both functions give the convention's result for any finite input whose result is finite.
- 4 vectors by hand (a block whose sum passes the doubles, and a result past them, for each
  function), a Python test with a round trip at `2^1021`; mutants 6 of 6.
