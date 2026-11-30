# ADR 0647: The memory polynomial amplifier model

Status: accepted, 2026-11-30. It goes with the memoryless amplifier models,
[ADR 0114](0114-amplifier-models.md) and [ADR 0646](0646-ghorbani-amplifier.md).

## Context

A wideband power amplifier has memory: its output depends on recent inputs as well as the
present one. Kim and Konstantinou (2001) modelled it with a memory polynomial, a sum over
delays `q` of memoryless polynomials in the delayed input:
`y[n] = Σ_{k=1}^{K} Σ_{q=0}^{Q} a_{kq}·x[n−q]·|x[n−q]|^{k−1}`. It is linear in the
coefficients, which is why predistortion work fits it by least squares.

## Decision

- **The API.**
  - Python: `memory_polynomial(samples, coefficients)` in `channel`; `coefficients` is a 2-D
    array, row `k` the order `k + 1`, column `q` the delay.
  - C#: `Channel.MemoryPolynomial(ReadOnlySpan<Complex> samples, Complex[][] coefficients)`,
    the same table as jagged rows, as the second-order-section tables are.
- **The form.**
  - Every order, odd and even, as the paper has it.
  - Samples before the record are 0, so the output has the input's length and starts cold.
  - Each output sums from 0, delay `q` outer and order `k` inner, both ascending, and
    `|x|^k` is the running product `1·r·r·…`, not a library power. So both languages do
    the same operations in the same order.
  - Samples are 1-D, read as complex (a real sample is `x + 0j`), and not checked, as in the
    other amplifier models. Empty samples give an empty output.
- **The rules.** The table has at least one row, every row has the same length, at least
  1, and every coefficient is finite. Otherwise `invalid_argument`. Python also rejects a
  table that is not 2-D.
- **No fitting here.** Estimating the coefficients from measured input and output is a
  separate, later function.

## Consequences

- **Vectors.** `vectors/generators/amplifier.py` sums the double loop in complex arithmetic
  from the definition: a pure delay, a memoryless cubic worked by hand, an even order, a
  full three-by-three table, and the argument errors.
- **Tests.** A table of one row and one column is a complex gain; one column is the
  memoryless polynomial; the output is causal (a change at sample `m` changes nothing
  before `m`).
