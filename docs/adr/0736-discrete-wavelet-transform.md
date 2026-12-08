# ADR 0736: Discrete wavelet transform, one level, periodic

Status: accepted, 2026-12-07. Amended by [ADR 0740](0740-dwt-scaling-only-where-needed.md),
which scales only where a sum could leave the doubles. Multilevel helpers are added by
[ADR 0741](0741-dwt-multilevel.md).

## Context

The library had filter banks with two bands (`linkwitz_riley`, `crossover_split`) but no
wavelet transform, and status's "Next slice to choose" asked for a new slice. The discrete
wavelet transform is the basic one: a two-band, critically sampled, orthonormal filter bank.
Implementations differ in four places that change every coefficient: the filters' scaling
(orthonormal, or summing to 1 or 2), the sign and order of the wavelet filter, the phase of the
downsampling, and the extension at the ends (periodic, symmetric, zero). PyWavelets, for one,
convolves with reversed filters and extends symmetrically by default, so its coefficients and
lengths differ from a periodic transform's.

## Decision

- **API.** `dwt(samples, wavelet)` returns `Dwt(approximation, detail)`, and
  `idwt(approximation, detail, wavelet)` the samples. C#: `Dsp.Dwt(samples, wavelet)` returning
  the record `Dwt`, and `Dsp.Idwt(approximation, detail, wavelet)`, with the enum `Wavelet`
  (`Haar`, `Db2`); Python names them `"haar"` and `"db2"`, as it names windows. One level: a
  caller takes more by transforming the approximation again. Real samples only.
- **Filters.** Orthonormal, `Σh² = 1`, `Σh = √2`: Haar `(1, 1)/√2`, Daubechies 2
  `(1 + √3, 3 + √3, 3 − √3, 1 − √3)/(4√2)`, each tap formed as written from the correctly
  rounded square roots, in the same operations in both languages. The wavelet filter is
  `g_j = (−1)^j h_{L−1−j}`, so Haar's detail is `(x_{2k} − x_{2k+1})/√2`.
- **Transform.** For `N` even and at least 2, `a_k = Σ_j h_j x[(2k + j) mod N]` and
  `d_k = Σ_j g_j x[(2k + j) mod N]`, `k = 0 … N/2 − 1`: correlation from the sample at `2k`,
  extended periodically. The periodic transform is an orthogonal matrix for every even `N`,
  `N = 2` included where Daubechies 2 wraps, so `idwt` is its transpose:
  `x[(2k + j) mod N] += h_j a_k + g_j d_k`. Both languages add in order of `j`, then `k`.
- **Scale.** The inputs are scaled by `2^−e`, `e` the binary exponent of the largest magnitude,
  and the outputs by `2^e`, so the result overflows only where it is past the doubles, and
  scaling the input by a power of 2 scales the result exactly, but where it is subnormal.
- **Arguments.** Finite, real; `dwt` needs an even, nonzero length, `idwt` two arrays of the
  same nonzero length; an unknown wavelet is an invalid argument.

## Consequences

- Expected values: Haar by hand; Daubechies 2 by a stdlib generator that forms the taps and
  sums in exact rationals of `√2` and `√3` to 40 digits (`decimal`), independent of the code.
- Mutants: Python 7 of 8 killed (the scaling, the wavelet filter's signs, the index, the
  inverse's sign and index, the even-length and equal-length checks); the survivor changes one
  tap by an ulp, `3·10⁻¹⁷`, below every tolerance. C# 6 of 6. The equal-length check
  survived at first, NumPy broadcasting `[1]` against `[1, 2]` into an error by luck; a
  longer approximation now tests it.
- More wavelets (higher Daubechies orders, symlets, coiflets) need taps from a spectral
  factorization; they are not built. Neither are other extensions. Multilevel helpers came
  later (ADR 0741).
- C# `Idwt` refuses more than `Array.MaxLength / 2` coefficients per array with
  `ArgumentException`, before reading or allocating (amended 2026-12-07 from the review): `2·half`
  wrapped past `int.MaxValue` and the allocation threw `OverflowException` after 16 GB of
  scratch. The test passes a span longer than its one-element array, which only the guard's
  place keeps from being read; so the test was not run before the fix, as it would read past the
  array. Python's integers do not wrap.
