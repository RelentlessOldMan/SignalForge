# ADR 0739: The Whittaker–Eilers trend takes orders up to 10

Status: accepted, 2026-12-07. Amends [ADR 0715](0715-whittaker-eilers.md).

## Context

ADR 0715 refused orders above 6 because the trend computed then, from the formed `LDLᵀ` at every
`λ`, was off by `4·10⁻⁶` at order 8 and `λ = 10⁸`. ADR 0731 replaced that, for `λ > 1`, with
Givens rotations of `[D_dᵀ; I/√λ]` and a seminormal solve, and ADR 0721 computes the weighted
trend by rotations too. The limit was not measured again after either change.

Measured 2026-12-07: random samples, half of them weighted with some weights 0, with the limit
taken out of a copy of the module. The trend was compared with the vector generator's exact
rational solve, at `λ = 10⁻³, 1, 10³, 10⁸, 10¹²`. The table shows the largest error over those
values of `λ` as a fraction of `max|x|`, all at `λ = 10¹²`:

| `n` | data | order 6 | order 8 | order 10 | order 12 |
|---|---|---|---|---|---|
| 40 | weighted | `2.4·10⁻⁹` | | `1.3·10⁻⁸` | `2.8·10⁻⁸` |
| 120 | unweighted | `1.7·10⁻⁹` | `2.1·10⁻⁹` | `5.8·10⁻⁹` | `1.2·10⁻⁸` |
| 120 | weighted | `3.0·10⁻¹⁰` | `4.1·10⁻⁹` | `2.4·10⁻⁸` | `5.9·10⁻⁷` |

At `n = 40`, unweighted, every order up to 12 stayed within `6·10⁻¹¹`. At `λ ≤ 10³`, unweighted,
order 10 is within `1.2·10⁻¹²` at `n = 120`; weighted it reaches `6·10⁻¹⁰` there and `1.1·10⁻⁹` at
`n = 40` (review of this ADR). Beyond 12 the `λ ≤ 1` path, which still forms `I + λD_dᵀD_d`,
degrades: at `λ = 1` and `n = 40` the error is `1.2·10⁻⁹` at order 16, `1.6·10⁻⁷` at 20 and
`3·10⁻⁵` at 24. The weighted trend at `λ = 10¹²` reaches `2·10⁻⁶` at order 16.

## Decision

- The trend, `whittaker_eilers` (C# `Dsp.WhittakerEilers`), weighted or not, takes integer
  orders from 1 to 10. Order 10 is at most about 10 times order 6's error in the table, and order
  12's weighted error is 20 times order 10's at `n = 120`. Outside the table the ratio is larger:
  a review of 2340 cases against exact rationals (orders 7 to 10, `n` up to 200, `λ` up to
  `10¹⁴`, five kinds of weights) found order 10 160 times order 6 with gaps at `n = 120` and
  `λ = 10¹⁴` (`5.4·10⁻⁷` against `3.4·10⁻⁹`), and its worst case `7.4·10⁻⁷`, at order 9 there.
  No case was worse than `10⁻⁶`, and both languages agreed to the bit on 1600 cases.
- The cross-validation score, `whittaker_eilers_cv`, keeps the limit of 6. Its loss is in
  `1 − h_ii`, which cancels terms of `Z`'s size, and `‖Z‖` grows as `n^2d` (status, Next).
- No code changes besides the check: nothing in either language was sized by the limit.

## Consequences

- **Limitation: orders above 10 are refused.** The error still grows with the order, `n` and
  `λ`, as ADR 0731 says. Order 11 is `invalid_argument`.
- **Vectors.** `order_too_high` moves from order 7 to order 11. Four new cases are exact
  rational solves from the generator: order 10 at `λ = 10³` and at `λ = 0.5`, order 7 at
  `n = 120` and `λ = 10⁸`, and a weighted order 10 with a gap.
