# ADR 0844: Short Leq and sound exposure with squares past the doubles

Status: accepted, 2026-12-14. Amends ADR 0170.

## Context

`block_leq` and `sound_exposure` squared the samples, then took each block's mean or divided the
sum by `fs`. Found in the review of ADRs 0161 to 0180, in both languages:

- `block_leq([1e154, 1e154], 1, 2)` gave `[inf]` where about `1e308` is right: the sum of the
  squares passes the doubles before the mean.
- `sound_exposure([1e154, 1e154], 1e10)` gave `inf` where about `2e298` is right, and
  `sound_exposure([1e155], 1e10)` `inf` where `1e300` is: the square itself passes the doubles.
- `sound_exposure([3e-170, 4e-170], 1e-300)` gave 0 where `2.5e-39` is right: the squares
  underflow.

## Decision

Each block, and the exposure's whole input, is divided by `2^k`, `k` the exponent of its largest
real or imaginary part, before squaring. That is exact, so the sum of squares is the same as
before scaled by `2^-2k` wherever nothing overflowed or underflowed. The mean is scaled back by
`2^2k`, `+inf` past the doubles. The exposure divides by `fs = m·2^f` as `m` (in `[0.5, 1)` in
Python, `[1, 2)` in C#, a factor of 2 apart, which does not change the rounding) and then scales
by `2^(2k − f)`: one rounding where the result is normal, as the plain division had.

Blocks are scaled one at a time, so a quiet block next to a loud one keeps its own range.

## Consequences

- 5 vectors (`block_leq.squares_past_the_doubles`, and the exposure cases
  `exposure_squares_past_the_doubles`, `exposure_square_past_the_doubles`,
  `exposure_complex_past_the_doubles` and `exposure_squares_underflow`), worked in fractions. A
  Python and a C# test. All of them fail on the old code.
- Mutants 15 of 15. A `sum == 0` branch in the exposure was equivalent (0 scales to 0), so it
  was removed. A first survivor showed no test had a complex sample whose imaginary part was the
  largest; one was added to each test.
