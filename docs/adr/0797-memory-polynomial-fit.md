# ADR 0797: The memory polynomial's least-squares fit

Status: accepted, 2026-12-09. It adds the fit that [ADR 0647](0647-memory-polynomial.md) left
for a later function.

## Context

The memory polynomial `y[n] = Σ_q Σ_k a[k][q]·x[n−q]·|x[n−q]|^k` is linear in its
coefficients. Given a measured input and output, the coefficients are a linear least-squares
problem. This is how a memory polynomial is identified for behavioural modelling or digital
predistortion (Kim and Konstantinou, 2001).

## Decision

- **The API.**
  - Python: `memory_polynomial_fit(samples, output, orders, delays)` in `channel`. It returns
    the `orders × delays` complex table, laid out as `memory_polynomial` takes it.
  - C#: `Channel.MemoryPolynomialFit(ReadOnlySpan<Complex> samples, ReadOnlySpan<Complex>
    output, int orders, int delays)`, returning a jagged `Complex[][]`.
- **Every sample counts.** The sum of squares runs over `n = 0 … N−1`, the model's cold start
  included, with `x` 0 before the record. This is exactly what `memory_polynomial` computes,
  so an output made by a table is fitted to that table up to rounding. Dropping the first
  `delays − 1` samples would be a different estimator, and that one would need its own name.
- **The basis.** Column `q·orders + k` holds `x[n−q]·|x[n−q]|^k`, the power as the model's
  running product. The delay is the outer index and the order the inner one, as the model
  sums.
- **The solve.** The normal equations would square the condition number, so the fit uses
  Householder QR without pivoting, as Prony and the amplitude fits do (ADRs 0679, 0711).
  - Python uses LAPACK through `numpy.linalg.qr`.
  - C# uses the library's own Householder solver from the amplitude fit, now internal and
    shared.
  - Before the solve, each column and the output are divided by `2^e`, `e` being the exponent
    of their largest real or imaginary part. Each coefficient is then multiplied back by
    `2^(e_output − e_column)`. Scaling by powers of two is exact. It keeps the hand-written
    C# QR from overflowing where LAPACK, which scales internally, would not. It also makes
    the rank test below relative to each column's size, so a high power of a large envelope
    does not swamp the rest.
  - A coefficient past the doubles comes back infinite, as for the amplitude fit.
- **Rank.** The samples do not determine the table when a diagonal entry of `R` is at most
  `2⁻⁴⁰` times the largest one. A constant envelope is the common case: `x·|x|^k` is then a
  multiple of `x`. An exactly zero entry alone would miss such cases, since rounding leaves
  about `10⁻¹⁶` there. `2⁻⁴⁰` (about `10⁻¹²`) leaves room for real, ill-conditioned fits
  while catching exact dependence. The C# solver takes the ratio as a parameter that defaults
  to 0, which leaves the amplitude fit's behaviour unchanged.
- **The rules.**
  - Samples and output must be 1-D, the same length and finite.
  - `orders` and `delays` must be integers of at least 1, with `orders·delays ≤ N`.
  - Every basis entry must be finite, or the samples' powers are past the doubles.
  - Otherwise the call fails with `invalid_argument`.

## Consequences

- **Vectors.** `vectors/generators/memory_polynomial_fit.py` works in exact complex
  fractions.
  - Every complex sample is a Pythagorean triple over a power of two, so its modulus, and
    with it every basis entry, is exact.
  - The normal equations are solved by Gauss–Jordan elimination in fractions, and only the
    answer is rounded.
  - The cases cover hand values, an output made by a table (the answer is that table to
    `10⁻¹⁴`), a noisy output, a square system, real data and a zero output, plus the
    rejections.
- **Tests.**
  - Fitting recovers random tables.
  - The hand values hold.
  - The residual is orthogonal to every column.
  - No nearby table fits better.
  - A square system interpolates.
  - Real data gives a real table.
  - Scaling by `2^±300` scales the coefficients exactly.
  - An output at the top of the doubles fits.
  - Constant envelopes and zero columns are rejected.
- **Not here.** The generalized memory polynomial's fit, other loss functions (weighted,
  regularized) and indirect learning for predistortion stay unbuilt.
