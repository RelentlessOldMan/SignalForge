# ADR 0761: Multilevel two-dimensional discrete wavelet transform

Status: accepted, 2026-12-08. Builds on [ADR 0760](0760-two-dimensional-dwt.md),
[ADR 0741](0741-dwt-multilevel.md) and [ADR 0743](0743-dwt-multilevel-scaled-once.md).

## Context

One level of the 2-D transform halves each axis. Image denoising and compression repeat it on
the approximation, as the 1-D multilevel transform does, so the coarse structure lands in a
small corner and the details sit level by level around it. ADR 0760 left this out as a further
slice.

## Decision

- `dwt2_multilevel(samples, wavelet, levels)` (C# `Dsp.Dwt2Multilevel`) returns
  `Dwt2Multilevel(approximation, horizontal, vertical, diagonal)`. The three detail fields are
  lists of arrays, coarsest first like `dwt_multilevel`. Level 1 is `dwt2(samples)`, and each
  later level is `dwt2` of the last approximation. Level `i` of each list (from 0) is
  `R/2^(L−i)` by `C/2^(L−i)`.
- `idwt2_multilevel(approximation, horizontal, vertical, diagonal, wavelet)` (C#
  `Dsp.Idwt2Multilevel`) starts from the approximation and applies `idwt2` with each level's
  three details in turn, coarsest first.
- Scaling as the 1-D multilevel pair: the input is scaled once by `2^−min(e, 0)`, with `e` the
  exponent of the largest magnitude over every array, and the outputs are scaled back. So no
  level rounds to the subnormals, and each output is rounded once to the subnormals at the end.
  Where nothing is subnormal, every level equals `dwt2` (or `idwt2`) exactly; tests check this
  in both languages. Each `dwt2` and `idwt2` call keeps its own scaling near the largest
  double (ADR 0760).
- An approximation past the doubles before the last level is `invalid_argument`, as in the 1-D
  pair. At the last level, a result past the doubles is `inf`.
- Rules:
  - `levels` must be an integer, at least 1.
  - The samples must be a rectangular array of real, finite rows, with a nonzero number of rows
    and of columns, each divisible by `2^levels`.
  - The three detail lists must hold the same nonzero number of arrays. Level `i` of each must
    be the approximation's shape times `2^i`.
  - Every coefficient must be real and finite.

  Anything else is `invalid_argument`.
- The C# record holds `double[][][]` lists. The vector format carries them as lists of 2-D
  arrays, and the C# runner now decodes a list whose items are 2-D arrays.

## Consequences

- 28 vectors in `dwt.json`. The expected values come from the exact transform in `decimal`,
  carried exactly from level to level and rounded once:
  - Haar by hand, two levels of 4 by 4;
  - db2 for three levels down to 1 by 1;
  - db4 on 8 by 16, where 8 taps wrap 2 rows;
  - db10;
  - subnormals;
  - two subnormal cases, one each way, where rounding level 1 first changes the result;
  - the last level past the doubles;
  - the inverses of Haar by hand, db3, db10 and subnormals;
  - 16 error cases, including an approximation past the doubles before the last level, in each
    direction.
- Tests in both languages cover:
  - inversion and energy for every wavelet;
  - equality with `dwt2` applied level by level (exact);
  - the shapes, coarsest first;
  - refusing past the doubles;
  - the argument rules.
- 67 Python tests fail on the old code. Mutants 20 of 20; the four scaling mutants survived
  until the two subnormal rounding vectors were added.
- Cost: `O(R · C · N_taps)` in all, since each level does a quarter of the work of the one
  before.
