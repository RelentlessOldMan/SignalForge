# ADR 0741: Multilevel discrete wavelet transform

Status: accepted, 2026-12-07; scaled once by ADR 0743.

## Context

ADR 0736 built one level of the periodic orthonormal DWT, with Haar and Daubechies 2, and left
multilevel helpers out. A multilevel transform applies `dwt` to the last approximation again,
`L` times, and is how the transform is used for denoising and compression. Callers can loop
over `dwt` themselves; the helpers fix the coefficient order, the length rules and what happens
when a level leaves the doubles, so both languages agree.

## Decision

- `dwt_multilevel(samples, wavelet, levels)` returns a list of `levels + 1` arrays,
  `[a_L, d_L, d_{L−1}, …, d_1]`, coarsest first (the order common elsewhere): `(a_1, d_1)` is
  `dwt(samples)`, and `(a_l, d_l)` is `dwt(a_{l−1})`. C# `Dsp.DwtMultilevel` returns
  `double[][]` in the same order.
- `idwt_multilevel(coefficients, wavelet)` inverts it: from `a = coefficients[0]`, for each
  later array `d` in turn, `a = idwt(a, d)`. C# `Dsp.IdwtMultilevel` takes
  `IReadOnlyList<double[]>`.
- Each level is `dwt` or `idwt` exactly, with its own scaling (ADR 0740), so `levels = 1`
  gives `dwt`'s arrays and one pair gives `idwt`'s samples, to the bit.
- Rules: `levels` an integer at least 1; the samples real, finite, a nonzero length divisible
  by `2^levels`; `coefficients` at least two real, finite arrays, the first two of the same
  nonzero length and each later one twice the one before. An unknown wavelet is an invalid
  argument, as in ADR 0736.
- An approximation past the doubles before the last level is `invalid_argument`: the next
  level would be given infinities. A detail is returned as it comes, `inf` where past the
  doubles (db2 of `[BIG, −BIG, BIG, −BIG]`, 2 levels, gives `d_1 = [inf, inf]`; amended
  2026-12-07 from the review), and the last level may be past the doubles, as one `dwt` or
  `idwt` may.

## Consequences

- **Limitation:** an intermediate approximation past the doubles is refused even where the exact
  result fits. Forward, `a_l` grows up to `√2` per level for a smooth signal, so a constant
  near the largest double fails at the second level. Inverse, `idwt([BIG], [BIG])` is
  `1.41 BIG`, though a third array can bring the samples back within the doubles.
- Expected values: the vector generator carries the `decimal` coefficients from level to level,
  so each case is the exact transform rounded once, not a chain of rounded levels.
- Mutants: Python 8 of 8, C# 8 of 8 (the intermediate checks in both directions, the level
  count, the detail order, the length rules, the count of arrays). The length rules and the
  intermediate checks change only the message, since a later `dwt` or `idwt` refuses the same
  input as an odd length, unequal arrays or infinite samples; the tests check the message.
