# ADR 0948: the order of the equalizer step factor

Status: accepted, 2026-12-17.

## Context

ADR 0942 computes the normalized step factor as `f = ((μ/P')·e)·2^-k` on the scaled regressor.
`P' ≥ 1`, so `μ/P'` can be as large as `μ ≤ 2`, and once a part of `e` is past `MAX/μ` the product
is infinite before the `2^-k` that would bring it back: one tap at step 2 on `x = 2^996`,
`d = 1.7e308` gave a tap of `inf + NaN j` where the exact tap is `5.1e8`, and the DFE's feedback
tap became `∞·0 = NaN`. Found by the review of ADRs 0941 to 0947.

## Decision

- Each part of `f` is `((μ/P')·part)·2^-k` as before, unless `(μ/P')·part` is infinite; then
  it is `(μ/P')·(part·2^-k)`. Elsewhere `f` is unchanged, bit for bit. Where the true factor is
  itself past the doubles, both orders give the infinity of its sign.
- The LMS, DFE, CMA and MMA generators mirror the rule (their output is unchanged); by-hand
  LMS and DFE vectors check the case in exact fractions.

## Consequences

- No existing vector changes.
