# ADR 0828: DCT on scaled input

Status: accepted, 2026-12-14. It amends ADR 0156, from the review of ADRs 0141 to 0160.

## Context

`dct` and `idct` added up the cosine-weighted values before applying the scale factor, in both
languages. Near the largest double, a partial sum could pass it even when every result is
finite:

- `dct([2^1023, 2^1023])[0]` is `√2·2^1023`, but the sum `2^1024` came first, giving `inf`.
- In C#, `idct(2^1023·[1.75, 1.75, −1.5, 0.5])` added its first two terms past the doubles.
  NumPy's matrix product adds in another order and missed this case, though the same risk
  applies to it.

## Decision

- The input is divided by `2^s`, exactly. `s` is the largest value's exponent when it passes
  500, and 0 otherwise.
- Each result, after its scale factor, is multiplied by `2^s`. A result past the doubles is
  `inf`, for example the unnormalized `2·Σ` of `[2^1023, 2^1023]`.
- Within the band nothing changes, so results are the old ones to the bit.
- Small inputs are not scaled up. A product of a tiny value and a cosine rounds once on the
  subnormal grid, an absolute error of at most `2^−1075` per term. That error is far below any
  tolerance a caller can use. Scaling up would also change results that are now bit-exact.

## Consequences

- Two vectors, exact in decimal: `dct.huge` and `idct.huge`. `dct.huge`'s second value is 0
  only in exact arithmetic; the float cosines leave about `1e292`. Its absolute tolerance is
  therefore `1e295`, about `1e−13` of `2^1023`.
- Tests in both languages check `dct` and `idct` of values times `2^1023` against the unscaled
  results, bit for bit.
- `mfcc` takes the orthonormal `dct` of logarithms, which are far from this range. Its own
  overflow, in the band sums, is a separate lead.
