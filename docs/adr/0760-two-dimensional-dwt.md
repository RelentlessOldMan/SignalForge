# ADR 0760: Two-dimensional discrete wavelet transform

Status: accepted, 2026-12-08. Builds on [ADR 0736](0736-discrete-wavelet-transform.md) and
[ADR 0740](0740-dwt-scaling-only-where-needed.md).

## Context

Images, spectrograms, range-Doppler maps and other 2-D data are transformed by the separable
2-D wavelet transform: the 1-D transform along each row, then down each column. One level
gives four quarter-size arrays: an approximation and three details, which respond to
horizontal edges, vertical edges and diagonal structure. It is the basis of 2-D wavelet
denoising and compression.

## Decision

- `dwt2(samples, wavelet)` (C# `Dsp.Dwt2`, taking `IReadOnlyList<double[]>`) returns
  `Dwt2(approximation, horizontal, vertical, diagonal)`, each `R/2` rows by `C/2` columns.
  Axis 0 runs down the columns and axis 1 along the rows:
  - approximation: low along both axes;
  - horizontal: high along axis 0, low along axis 1, so it responds to horizontal edges;
  - vertical: low along axis 0, high along axis 1;
  - diagonal: high along both.

  This is the naming other libraries commonly use for the same separable transform.
- The sums are `dwt`'s, with the same taps and the same order of terms, so `dwt2` equals `dwt`
  of each row followed by `dwt` of each column of both results. Tests check this exactly in both
  languages. In exact arithmetic the order of the axes doesn't matter.
- `idwt2(approximation, horizontal, vertical, diagonal, wavelet)` (C# `Dsp.Idwt2`) inverts it
  with `idwt`'s sums: down each column (approximation with horizontal, vertical with diagonal),
  then along each row.
- Scaling: the samples are scaled once by `2^−s`, with `s = min(e, 0) + max(e − 1020, 0)` and
  `e` the exponent of the largest magnitude, and the outputs are scaled back by `2^s`. Below 1
  this brings the top into `[1, 2)`, so no pass rounds to the subnormals and each output is
  rounded once. Above, the top stays below `2^1021`: every partial sum of both passes is then
  below `(Σ|h|)² · 2^1021 < 6.4 · 2^1021`, which is less than the largest double. So nothing
  leaves the doubles unless the result itself does. A result past the doubles is `inf`. `dwt`'s
  limit, one step below `2^1023`, would not do: the first pass can grow the top by `Σ|h|`
  (2.53 for db10), and a second pass's partial sums can then pass the largest double while the
  result does not. A vector shows this. The inverse is scaled the same way over all four arrays.
- Rules: samples must be a rectangular array of real, finite rows, with an even, nonzero number
  of rows and of columns. The four coefficient arrays must be rectangular, real, finite, not
  empty and all the same shape. Anything else is `invalid_argument`.
- Multilevel 2-D, the stationary 2-D transform and 2-D denoising are left out for now. Each is
  a further slice built on this one.

## Consequences

- 27 vectors in `dwt.json`. The expected values come from the exact transform in `decimal`,
  rounded once:
  - Haar by hand, 2 by 2 and 2 by 4;
  - db2, db4 on 6 by 8, and db10;
  - subnormals;
  - near the largest double and past it;
  - partial sums past the largest double with a finite result (db10, 20 by 20);
  - the inverses of Haar by hand, db3 (2 by 3), db10 and subnormals, and one near the largest
    double;
  - 13 error cases.
- Tests in both languages cover:
  - inversion and energy for every wavelet;
  - equality with `dwt` along rows then columns (exact);
  - a rank-1 input giving the outer products of the 1-D transforms, which pins which detail is
    which;
  - subnormals rounded once;
  - the partial sums past the doubles;
  - the argument rules.
- Mutants 17 of 17.
- Cost: `O(R · C · N_taps)`.
