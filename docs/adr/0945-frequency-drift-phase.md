# ADR 0945: the frequency drift phase far into the samples

Status: accepted, 2026-12-17.

## Context

ADR 0930's `frequency_drift` reduced `h` to its fraction but then rounded `h·n²` to a double
before taking off the whole cycles, so the phase error grew as `n²·ε`: `7e-5` rad at `n = 1e6`
for `h = 0.3`, of order 1 near `n = 1e8`, and `n·n` itself was inexact past `2^26.5`.

## Decision

- Each product is split into its rounded value and its exact error. With `n2 = n·n`,
  `p = h·n2` and `q = ν·n`, `t = (p − round(p)) + (q − round(q))`, where each difference is exact
  (a double's distance to its nearest integer always is), then
  `t += (ε(h, n2, p) + ε(ν, n, q)) + h·ε(n, n, n2)`, `ε(a, b, p) = a·b − p` exactly, and
  `u = t − round(t)`. The error terms are up to about `n²·2^-53` in size, so adding them rounds at
  about `n²·2^-105` cycles: the phase is within about `2^-53 + n²·2^-105` cycles, the doubles' own
  accuracy up to `n ≈ 10⁸`. Against exact fractions at `h = 0.3`, `ν = 0.1` the error measured
  `1.3e-14` cycles at `n = 2^31` and `1.7e-9` at `n = 2^40` (corrected 2026-12-17 from "accurate
  to the doubles at any `n`", after the review of ADRs 0941 to 0947).
- C# takes `ε` from `Math.FusedMultiplyAdd(a, b, −p)`. NumPy has no fused multiply-add, so
  Python uses Dekker's two-product with Veltkamp splitting, which gives the same exact value for
  parts under about `2^996` (here `|h|, |ν| < 1` and `n` below `2^53`).
- The generator computes `ν·n + h·n²` in exact fractions of the doubles `ν` and `h`, which is
  independent of either method, and adds a 3000-sample case at `1e-13` that the old rounding
  fails (`1e-9` rad there).

## Consequences

- Short inputs change in the last bits only, as do the regenerated expected values of the
  existing vectors.
- The cost is a few more operations per sample.
