# ADR 0689: The runs test at a power-of-2 scale

Status: accepted, 2026-12-02. Amends [ADR 0361](0361-runs-test.md).

## Context

ADR 0686's probe found that `runs_test` raised "the runs variance must be above 0" at `2^1023`.
The sum overflowed, so the mean was `+∞` and every sample was labelled below it. Both languages
did this. Subnormal records also failed: for `0, a, 0, a, 0` with `a = 2^−1074` the mean `2a/5`
rounds to 0, so the zeros were dropped as equal to it.

The labels depend only on the side of the mean, so scaling by a power of 2 does not change them.
But scaling a record so its largest value is near 1 can flush values far below the largest to 0
and move them onto the mean, where they would be dropped. So the scale goes no further than
needed.

## Decision

With `e` the exponent of the largest `|x|` and `b` the bit length of `N`, the samples are
multiplied by `2^−s`:

- `s = e` when `e < −900`, which brings the largest into `[1, 2)`. Scaling up is exact.
- Otherwise `s = max(0, e + b + 1 − 1023)`, the rule of [ADR 0640](0640-horn-overlap-far-apart.md):
  every partial sum is below `N·2^(e+1−s) ≤ 2^1023`, with one guard bit for rounding.

Records with `e + b + 1 ≤ 1023` and `e ≥ −900` are not scaled, so their results are unchanged.

## Consequences

- Tests in both languages:
  - two records past the doubles (one whose sum is `24.5·2^1023`, so a shift 2 short
    overflows) give the unscaled result;
  - the subnormal record gives the unscaled result;
  - `2^1000, −2^1000, t, −t, t` with `t = 2^−80` gives the hand result. Scaling it into
    `[1, 2)` would flush `t` to 0.
- Fail first: 2 tests in Python and 3 in C# failed on the old code. The far-below test passed,
  since the old code did not scale.
- Mutants:
  - Caught in both languages: no scaling, never up, never down, always into `[1, 2)`, the down
    shift 2 short, and (C#) labels from the unscaled values.
  - A shift 1 short survives. The guard bit only matters when rounding lifts a sum to `2^1024`.
- Vectors: the three records, from exact rationals.
