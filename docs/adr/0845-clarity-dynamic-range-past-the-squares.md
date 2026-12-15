# ADR 0845: Clarity with a dynamic range past the squares

Status: accepted, 2026-12-14. Amends ADR 0172.

## Context

`clarity` and `definition` squared the whole response over one power of 2, that of its largest
value (ADR 0630), then summed the early and late parts. A part more than about `2^540` below the
largest value squares to 0 at that scale. Found in the review of ADRs 0161 to 0180, in both
languages:

- `clarity([1, 1e-170], 1, time=1)` gave `+inf` where about 3400 dB is right, and
  `clarity([1e-170, 1], 1, time=1)` `−inf` where about −3400 dB is.
- `clarity([1e300j, 1e-300], 1, time=1)`: about 12000 dB, a ratio of energies itself past the
  doubles, gave `+inf`.

## Decision

Each part is summed over the power of 2 of its own largest real or imaginary value, as
`block_leq` does per block (ADR 0844): `E = s·2^e`, `s` near 1 to `4N`.

- Clarity is `10 log10(2^d·s_early/s_late)`, `d = e_early − e_late`, while `|d| < 900`. The
  scaling is exact, so this is the old quotient wherever nothing underflowed before. Past that, the
  ratio is not a double, and the result is `10 (log10(s_early/s_late) + d log10 2)`. The second
  form is not used throughout: near 0 dB its two terms cancel, and
  `clarity([1, 1 − 2^-40], 1, time=1)`, about `7.9e-12` dB, came out `7e-5` off in relative terms.
- Definition rescales both energies to the larger `e`, where a part far below the other rounds
  to 0 once, as it should. An energy that is 0 returns 1 or 0 first: otherwise its `e`, 0, could be
  the larger, and a lone tiny part would round to 0 and give `0/0`.

## Consequences

- 6 vectors. The 3 `dynamic_range_*` clarity cases, and a Python and a C# test, fail on the old
  code. `near_zero_db` and the two `definition_lone_tiny_*` cases pass on the old code; they
  guard the `|d| < 900` form and definition's zero checks, which mutants showed were otherwise
  untested.
- Mutants 17 of 17.
