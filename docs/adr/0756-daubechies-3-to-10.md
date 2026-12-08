# ADR 0756: Daubechies 3 to 10

Status: accepted, 2026-12-08. Amends [ADR 0736](0736-discrete-wavelet-transform.md) and the
bound of [ADR 0740](0740-dwt-scaling-only-where-needed.md).

## Context

The wavelet transforms (`dwt`, `idwt`, the multilevel pair and `wavelet_denoise`) took Haar and
Daubechies 2, whose taps have closed forms. Higher orders have no closed form; their taps come
from a spectral factorization.

## Decision

- The wavelets `"db3"` to `"db10"` (C# `Wavelet.Db3` to `Wavelet.Db10`), `2N` taps each,
  extremal phase (Daubechies' table, largest taps first). `"db1"` stays unnamed: it is `"haar"`.
- The taps are written as literals in both languages, the same 17-digit doubles: the nearest
  doubles of the taps from the factorization of `cos^2N(w/2) P(sin²(w/2))`, with
  `P(y) = Σ_{k<N} C(N − 1 + k, k) y^k`, taking for each root `y_i` of `P` the zero inside the
  unit circle of `z² − (2 − 4y_i)z + 1`. `h` holds the coefficients of
  `(w + 1)^N Π(w − z_i)` in descending powers, scaled to sum `√2`.
  The vector generator computes them with Durand–Kerner in `decimal` at 80 digits. There they
  are orthonormal to `10⁻⁷⁸` and have `N` vanishing moments, and db3, db4 and db10 match the
  published table. Computing them at run time in doubles would cost digits and need a
  polynomial root finder in both languages.
- The scaling of ADR 0740 is unchanged. `Σ|h|` is above 2 from Daubechies 5, up to 2.53 at
  Daubechies 10, so a partial sum can pass the doubles. It does so only where the taps summed
  so far have `Σ|h| > 2`, and the rest is then at most `Σ|h| − 2 < 1` times the largest input.
  The result is then past the doubles too. So any order with `Σ|h| < 3`, Daubechies 17 and
  below, keeps every result exact or `inf`. A probe of 78148 coefficients of db5 to db10 near the
  largest double, forward and inverse, against exact `decimal` sums found none wrong
  (22981 past the doubles).
- ADR 0747's bound for `wavelet_denoise` becomes `2^960 · 2^31.5 · 2.53 < 2^993`, still far
  below the largest double.

## Consequences

- 32 vectors:
  - an impulse for each order, exact, which pins every tap to the nearest double;
  - 12 samples forward and inverse;
  - db4 of a cubic and db10 of a polynomial of degree 9;
  - db10 past the doubles and db6 inverse near them;
  - db8 of subnormals, exact;
  - db7 multilevel and db9 multilevel inverse.
- The unknown-wavelet vectors and tests now use `db11` (C# `(Wavelet)10`), and `db1` is refused.
- Tests in both languages: `N` vanishing moments and not `N + 1`, energy and inversion, and
  power-of-2 scaling for every order.
- Mutants 7 of 7: a tap one ulp off (three), a table entry missing or misnamed (two), and
  the taps reversed.
