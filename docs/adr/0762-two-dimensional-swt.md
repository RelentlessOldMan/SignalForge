# ADR 0762: Two-dimensional stationary wavelet transform

Status: accepted, 2026-12-08. Builds on [ADR 0757](0757-stationary-wavelet-transform.md),
[ADR 0760](0760-two-dimensional-dwt.md) and [ADR 0743](0743-dwt-multilevel-scaled-once.md).

## Context

The decimated 2-D transform (ADRs 0760 and 0761) changes when an image moves by one pixel.
Image denoising and edge and texture analysis therefore often use the undecimated form: every
coefficient is kept at every level, so the transform of a shifted image is the shifted
transform. In 1-D this is `swt` (ADR 0757); ADR 0760 left the 2-D form out as a further slice.

## Decision

- `swt2(samples, wavelet, levels)` (C# `Dsp.Swt2`) returns
  `Swt2(approximation, horizontal, vertical, diagonal)`, every array the samples' shape, the
  three detail fields lists coarsest first. Level `l` applies `swt`'s sums, with the taps
  `2^(l−1)` apart, along each row of the last approximation and then down each column of both
  results. The detail names are those of `dwt2`: horizontal is high down the columns and low
  along the rows, vertical the reverse, diagonal high along both.
- `iswt2(approximation, horizontal, vertical, diagonal, wavelet)` (C# `Dsp.Iswt2`) starts from
  the approximation. For each level's details in turn, coarsest first, it applies `iswt`'s
  sums (the transpose with every tap halved) down each column, approximation with horizontal
  and vertical with diagonal, and then along each row. This inverts exactly in exact
  arithmetic, since `H^T H + G^T G = 2I` along each axis.
- Scaling, in two layers:
  - Each level, forward and inverse, is scaled as `dwt2`: its input is scaled once by `2^−s`,
    `s = min(e, 0) + max(e − 1020, 0)`, and its outputs are scaled back. Both passes' partial
    sums then stay inside the doubles unless the result leaves them. The halved taps sum to
    `Σ|h|`, so the inverse has the same bound.
  - The whole is scaled as the multilevel pair, `2^−min(e, 0)` over every array, so no level
    rounds to the subnormals and each output is rounded once.
- An approximation past the doubles before the last level is `invalid_argument`. At the last
  level, a result past the doubles is `inf`.
- Rules:
  - `levels` must be an integer, at least 1.
  - The samples must be a rectangular array of real, finite rows, with a nonzero number of rows
    and of columns, each divisible by `2^levels`. This is `swt`'s rule on each axis; it keeps
    each level's taps from wrapping onto themselves unevenly.
  - The three detail lists must hold the same nonzero number of arrays, every array the
    approximation's shape, its rows and columns divisible by `2^L` for `L` the number of
    levels.
  - Every coefficient must be real and finite.

  Anything else is `invalid_argument`.

## Consequences

- 31 vectors in `dwt.json`. The expected values come from the exact transform in `decimal`,
  carried exactly from level to level and rounded once:
  - Haar on 2 by 2 and two levels of 4 by 4;
  - db2 for three levels;
  - db4 on 8 by 16;
  - db10 on 4 by 4, where 20 taps wrap often;
  - subnormals;
  - a subnormal case each way where rounding level 1 first changes the result;
  - partial sums past the largest double with a finite result, each way. In the forward case,
    db10 on 20 by 20. In the inverse case, db10 on 20 rows by 2 equal columns: half the largest
    double with the taps' signs puts one sum down the columns at `Σ|h|` times it, while the
    result is that over `√2`.
  - the last level past the doubles;
  - the inverses of Haar, db3, db10 and one near the largest double;
  - 16 error cases, including an approximation past the doubles before the last level, each
    way.
- Tests in both languages cover:
  - inversion for every wavelet;
  - the weighted energy: 4 times each approximation's energy is the next level's four arrays';
  - level 1 equal to `dwt2` at the even rows and columns, and to `swt` by rows then columns
    (both exact);
  - exact shift invariance under a circular shift of both axes;
  - refusing past the doubles;
  - the argument rules.
- 86 Python tests fail on the old code. Mutants 24 of 24; the two inverse step-scaling mutants
  survived until the inverse partial-sum vector was added.
- Cost: `O(L · R · C · N_taps)`, and `3L + 1` arrays of the samples' size.
