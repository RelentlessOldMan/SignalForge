# ADR 0743: The multilevel wavelet transform scales once

Status: accepted, 2026-12-07. Amends ADR 0741.

## Context

The review of ADR 0741 found that intermediate levels in the subnormals round to that grid
before the next level reads them: haar of `[3·2⁻¹⁰⁷⁴, 0, 0, 0]`, 2 levels, gave `a_2 = 2⁻¹⁰⁷⁴`
against the exact `1.5·2⁻¹⁰⁷⁴`, which rounds to `2·2⁻¹⁰⁷⁴`; haar of `[7·2⁻¹⁰⁷⁴, 0, …]`, 3
levels, gave `3·2⁻¹⁰⁷⁴` against `7/(2√2) = 2.47`. One `dwt` scales small samples up so its sums
are exact before one rounding (ADR 0740), but each level scales down again on its way out.

## Decision

- `dwt_multilevel` scales the samples once by `2^−s`, `s = min(e, 0)`, `e` the exponent of the
  largest magnitude (`2^e ≤ max < 2^(e+1)`), so a largest magnitude below 1 is brought up to
  `[1, 2)`. Every level runs on the scaled values, and each output array is scaled back by
  `2^s`, rounding once. `idwt_multilevel` does the same with `s` from every coefficient array.
- Where nothing is subnormal, scaling by a power of 2 is exact both ways, so the results are
  those of `dwt` and `idwt` level by level, to the bit.

## Consequences

- The intermediate approximation check (ADR 0741) runs on scaled values; with `s ≤ 0` they are
  never larger, so it refuses the same cases.
- Samples spanning more than about 1022 binary orders below the largest still lose their
  smallest digits, absolutely below `2⁻¹⁰⁷⁴` times the largest's scale, as one `dwt` does.
- Vectors `multilevel_subnormal_haar`, `multilevel_subnormal_db2` and
  `multilevel_inverse_subnormal`, exact in decimal and rounded once; the generator refuses a
  subnormal result within `10⁻⁶` ulp of a tie, so the code's rounding of scaled levels cannot
  flip it.
- Mutants: skipping the scaling, forward or inverse, in either language, killed (4 of 4). The
  exponent itself is free: scaling to `[1/2, 1)` or `2⁶⁰` higher gives the same bits on every
  case but those spanning more than about 1000 binary orders (equivalent, 2 survivors).
