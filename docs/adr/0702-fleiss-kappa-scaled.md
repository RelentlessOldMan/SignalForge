# ADR 0702: Fleiss' kappa of counts at a power-of-2 scale

Status: accepted, 2026-12-02. Amends [ADR 0382](0382-fleiss-kappa.md).

## Context

ADR 0686's every-op probe flagged Fleiss' kappa with counts near `2^1023`. Its row term
`(Σ_j n_ij² − n)/(n(n − 1))` squares the counts, so from counts near `2^512` the squares pass the
doubles and the result was NaN, without an error, in both languages. `[[x, x], [2x, 0]]` gave
NaN from `x = 2^600`, though κ is `1/3 − O(1/x)`. The row and column sums overflow nearer
`2^1023`.

## Decision

Both languages multiply the counts by `u = 2^−e`, with `e` the exponent of the largest count,
after checking that they are whole and not negative. One rating is then `u`, `n` becomes `nu`
and the row term `(Σ_j (n_ij u)² − (nu)u)/((nu)(nu − u))`, which is the same quotient. The
scaling is exact unless a scaled square underflows, and such a square is below an ulp of the
largest square in its row. Results in the normal range are bit for bit as before: 3002 random
tables and every vector agreed.

## Consequences

- Tests in both languages: `[[x, x], [2x, 0]]` at `x = 2^600` and `2^1022` gives 1/3 within an
  ulp or two. Both failed (NaN) on the old code in each language.
- Mutants: removing the scaling, checking `n ≥ 2` against the scaled `n` or leaving `u` out of
  either part of the row term fails the tests in both languages. Scaling the largest count to
  `[2, 4)` instead of `[1, 2)` survives: it is equally exact.
- Vectors: the same two tables, with `P̄ = 3/4 − 1/(4(2x − 1))` and `P̄_e = 5/8` exact in
  rationals.
