# ADR 0824: Harmonic-to-noise by exact remainder

Status: accepted, 2026-12-14. It amends ADR 0143, from the review of ADRs 0141 to 0160.

## Context

`harmonic_to_noise` found each bin's nearest multiple of `f0` as `m = ⌊f/f0 + 1/2⌋` and tested
`|f − m·f0| ≤ half_width`. Both steps can pass the doubles. With `f0 = 2^1023` the bin
`1.75·2^1023` has `m = 2`, so `m·f0 = 2^1024` overflowed and the bin, `2^1021` from it, was
counted as noise. With `f0 = 2^−1060` the quotient `f/f0` overflowed for every bin from 1 Hz up,
so every bin was noise. And with `f0 = 2^−1074` the check `half_width < f0/2` refused even
`half_width = 0`, since `f0/2` rounds to 0. Both languages did this.

## Decision

The distance to the nearest multiple is `min(r, f0 − r)` with `r = fmod(f, f0)` (C# `%`). The
remainder is exact, and so is `f0 − r` for `r ≥ f0/2` (Sterbenz), so the distance is exact
wherever `m` fits. The test `m ≥ 1` becomes `2f ≥ f0`, which holds whenever `2f` overflows. The
check becomes `2·half_width < f0`, exact.

## Consequences

- Wherever the old `m·f0` and `f/f0` were exact, as for every bin rule this repo has used, the
  classification is unchanged. Where `f/f0 + 1/2` rounded, the new one is the exact one.
- Two vectors by hand: `f0 = 2^−1074` with `half_width = 0` (every bin from 1 Hz is a multiple)
  and bins `k·2^1021` against `f0 = 2^1023`. Tests in both languages run the same two setups.
