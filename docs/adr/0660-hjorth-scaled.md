# ADR 0660: Hjorth parameters divide the samples by a power of 2

Status: accepted, 2026-11-30. Amends ADR [0324](0324-hjorth-parameters.md).

## Context

Mobility and complexity are square roots of ratios of variances, so they do not depend on the
scale of the samples; the activity `var(x)` is proportional to its square. A parity probe with the
samples times `2^540` found the variances past the doubles, `∞/∞`, NaN in both languages. At
`2^−540` they underflow to 0 and the function raised "must vary" for samples that vary, and near
`2^511` only `var(dd)` overflows, so the complexity came out `+∞`.

## Decision

With `e` the exponent of the largest `|x|` (0 when all are 0), the samples are multiplied by
`2^−e` before the differences and variances; the "must vary" check uses those. The activity is
multiplied by `2^(2e)` at the end, `+∞` past the doubles and rounded toward 0 below them.
Scaling by a power of 2 commutes with rounding, so results that were in range do not change.

## Consequences

- Three vectors: alternating at `2^511`, mixed at `2^−540` (activity rounds to 0), and square at
  `2^540` (activity `+∞`). All three failed in both languages before.
- Mutation checks: no scaling failed all three in both languages; the activity times `2^e`
  instead of `2^(2e)` failed all three.
