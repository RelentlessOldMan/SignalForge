# ADR 0952: the equalizer step factor taken at the part's own scale

Status: accepted, 2026-12-17.

## Context

ADR 0948 computes each part of the normalized step factor as `((μ/P')·part)·2^-k`, or as
`(μ/P')·(part·2^-k)` where the first product is past the doubles. The mirror case was left: when
the regressor is tiny, `k` is negative, and `(μ/P')·part` can fall under the normal doubles,
losing bits in the subnormals before the `2^-k` brings it back. One tap from 1 at step 0.3 on
`x = 5e-320`, `d = 1.7e-319` gave a tap of `1.7200688` where the exact tap is `1 + μ(d − x)/x =
1.72`, off by `4.0e-5`; at `x = 1e-315`, `d = 3.3e-315`, `μ = 0.7`, off by `1.9e-10`. LMS, DFE,
CMA and MMA share the step. Found by the review of ADRs 0948 to 0951.

## Decision

- Each nonzero finite part of `e` is taken as `m·2^j`, `1 ≤ |m| < 2` (`frexp` in Python,
  `ILogB` in C#), and that part of the factor is `((μ/P')·m)·2^(j−k)`: `(μ/P')·m` is a normal
  double whenever `μ/P'` is, so the only rounding to the subnormals, or past the top, is the
  last one. A zero or non-finite part is `((μ/P')·part)·2^-k` as before.
- Scaling by a power of 2 is exact away from the ends of the doubles, so the factor is unchanged,
  bit for bit, wherever `(μ/P')·part` and the factor are normal doubles; it covers ADR 0948's
  overflow case with the same result, and replaces that rule's two branches with one.
- The LMS, DFE, CMA and MMA generators mirror the rule (their output for existing cases is
  unchanged); by-hand LMS and DFE vectors check the case in exact fractions.

## Consequences

- No existing vector changes.
- A step `μ` itself in the subnormals still rounds `μ/P'` there; that is the argument's own
  precision, not the step's.
