# ADR 0954: a Class A ratio under the normal doubles at small power

Status: accepted, 2026-12-17.

## Context

ADR 0953 takes the Class A sum at `P·2^−2h`, with `P·2^−2h` in `[1/2, 2)`, where the smallest `sₘ`
is under the normal doubles and `P < 1/2`. Where the ratio `(m/A + G)/(1 + G)` is itself under the
normal doubles (`G` below `2^−1022`, at `m = 0`), `P·2^−2h` times it is still subnormal and rounds
to a few bits unless `P·2^−2h` is a power of 2. The review of ADRs 0952 and 0953 found and probed
it: `P = 0.4`, `A = 1`, `G = 1e-320` at `|z|²/s₀ = 720` was off by `8.5e-2`, and `P = 0.49` by
`7.2e-3`. The code had the same error before ADR 0953. ADR 0953, the conventions and the generator
take `sₘ` as `P` times the ratio there.

## Decision

- In ADR 0953's rescaled sum, an `sₘ` that is still under the normal doubles is taken as
  `(P·2^−2h)·(ratio·2^600)`, a normal double, with the `2^−600` carried into `r²/sₘ` (its scale
  `2^(2(k−h)+600)`) and into `ln sₘ` (`+ (2h − 600)·ln 2` in place of `+ 2h·ln 2`). Its term is
  always taken in logs.
- The ratio is the convention's double, `_class_a_terms` / `ClassATerms` at `P = 1`.
- Elsewhere nothing changes.

## Consequences

- The probes are now right to about `1e-13`: a term in logs keeps about `(|ln sₘ| + t)·2^−53`,
  `1.6e-13` at `t = 720`. The tests allow `3e-13` there.
- No existing vector moves. A new vector, `ratio_under_the_normal_doubles` (`P = 0.4`), fails on
  the old code.
