# ADR 0796: Morgan's generalized memory polynomial

Status: accepted, 2026-12-09. It extends the memory polynomial,
[ADR 0647](0647-memory-polynomial.md).

## Context

The memory polynomial raises each delayed sample only to powers of its own envelope. Morgan,
Ma, Kim, Zierdt and Pastalan (2006) added cross terms between a sample and the envelope of the
samples before it (lagging) and after it (leading), which fit real amplifiers better for few
more coefficients. It is still linear in the coefficients:
`y[n] = Σ_{k=0}^{Ka−1} Σ_{l=0}^{La−1} a_{kl}·x[n−l]·|x[n−l]|^k
 + Σ_{k=1}^{Kb} Σ_{l=0}^{Lb−1} Σ_{m=1}^{Mb} b_{klm}·x[n−l]·|x[n−l−m]|^k
 + Σ_{k=1}^{Kc} Σ_{l=0}^{Lc−1} Σ_{m=1}^{Mc} c_{klm}·x[n−l]·|x[n−l+m]|^k`.

## Decision

- **The API.**
  - Python: `generalized_memory_polynomial(samples, aligned, lagging=None, leading=None)` in
    `channel`. `aligned` is the memory polynomial's 2-D table; `lagging` and `leading` are 3-D
    tables or `None` for no such terms.
  - C#: `Channel.GeneralizedMemoryPolynomial(ReadOnlySpan<Complex> samples, Complex[][]
    aligned, Complex[][][]? lagging = null, Complex[][][]? leading = null)`, jagged as the
    memory polynomial's table is.
- **The indices follow the paper.** `b[k][q][m]` multiplies `x[n−q]·|x[n−q−m−1]|^(k+1)`: the
  cross terms start at the first power, as Morgan's `k` starts at 1 (power 0 would only repeat
  an aligned linear term), and at a shift of 1. So index 0 is the paper's first term on every
  axis, and a published table is used as it stands.
- **Outside the record.** `x` is 0 before the record, as for the memory polynomial, and after
  it, so a leading term near the end sees an envelope of 0 and the output keeps the input's
  length.
- **The order of the sums.** Each output is the memory polynomial's sum of `aligned`, then the
  lagging terms, then the leading ones, each with the delay `q` outer, the shift `m` next and
  the power `k` inner, all ascending, the power the running product `r·r·…`. With neither
  cross table, the result is the memory polynomial's exactly.
- **The rules.** `aligned` as the memory polynomial's coefficients, its errors naming
  `aligned`; `lagging` and `leading` absent, or with at least one plane, every plane the same
  shape with at least one row and one column, and every coefficient finite. Otherwise
  `invalid_argument`, naming the table. Python also rejects a table with the wrong number of
  axes. The tables are checked before anything is computed.
- **Shared code.** The memory polynomial's table check and double sum become helpers taking
  the table's name (Python `_coefficient_table` and `_memory_sum`, C# `CheckTable`); its
  messages are unchanged.
- **No fitting here**, as for the memory polynomial.

## Consequences

- **Vectors.** `vectors/generators/generalized_memory_polynomial.py` computes every term on
  its own with a library power, straight from the definition; the small cases are worked by
  hand too. A table with the wrong number of axes is a Python test only: C#'s types rule it
  out. The C# runner's decoder now reads an array of complex tables, and Python's passes a
  ragged table inside a 3-D one through for the library to reject.
- **Tests.** The memory polynomial exactly with no cross terms, every term on its own for
  random shapes, hand values for each axis, lagging terms causal and leading ones reaching `M`
  samples ahead, linearity in the coefficients, and the rejections.
