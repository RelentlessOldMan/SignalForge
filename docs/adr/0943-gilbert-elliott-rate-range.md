# ADR 0943: the Gilbert–Elliott error rate at the ends of the doubles

Status: accepted, 2026-12-17.

## Context

ADR 0935's mean error rate `(p_bg·e_g + p_gb·e_b)/(p_gb + p_bg)` was computed as written, so the
products underflowed for small but valid probabilities: `(5e-324, 5e-324, 0.5, 0.5)` gave 0, not
0.5, and `(1e-200, 1e-200, 1e-200, 3e-200)` gave 0, not `2e-200`.

## Decision

- With `s = p_gb + p_bg` (at most 2, so it never overflows), the rate is
  `(p_bg/s)·e_g + (p_gb/s)·e_b`. Each weight is in `[0, 1]` and a ratio of its own, so a product
  underflows only where its true value is below the doubles.
- Not `q = p_gb/s` and `(1 − q)·e_g + q·e_b`: `1 − q` loses the good state's weight when it is
  below the doubles' resolution near 1 (`p_bg = 1e-20` beside `p_gb = 1` gave 0 for `e_g = 1`,
  `e_b = 0`; the rate is `1e-20`).
- New vectors in `bit_errors.json`, checked in exact fractions: subnormal transitions, tiny
  everything, and the tiny good-state weight.

## Consequences

- Results inside the old range can change in the last bit (two divisions instead of one).
